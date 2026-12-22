    use russh::client::{self, AuthResult, KeyboardInteractiveAuthResponse};
    use russh::keys::{known_hosts, PublicKeyOrCertificate};
    use russh::{ChannelMsg, MethodKind};
    use serde::Serialize;
    use tokio::io::{AsyncWriteExt,AsyncBufReadExt,BufReader};
    use std::sync::{atomic::{AtomicBool, Ordering}, Arc, Mutex};
    use std::time::Duration;
    use tokio::net::TcpListener;
    use tokio::io::copy_bidirectional;
    use tokio::task::{JoinHandle, JoinSet};
    use tauri::{Emitter, Manager};
    use tokio::sync::oneshot;
    use tokio::time::timeout;
    use uuid::Uuid;

    const REQUEST_TIMEOUT: Duration = Duration::from_secs(90);
    const CONNECT_TIMEOUT: Duration = Duration::from_secs(125); // includes optional host trust dialog
    const SSH_TIMEOUT: Duration = Duration::from_secs(25);

    const LOOPBACK_BIND: &str = "127.0.0.1:0";

    #[derive(Default)]
    pub struct NativeSshState {
        busy: AtomicBool,
        pending: Mutex<Option<Pending>>,
        login: Mutex<Option<CachedLogin>>,
        tunnel: Mutex<Option<NativeTunnel>>,
    }
    struct CachedLogin {
        username: String,
        ssh: Arc<client::Handle<KnownHostHandler>>,
    }
    struct NativeTunnel {
        session_id: String,
        job_id: String,
        url: String,
        compute: Arc<client::Handle<KnownHostHandler>>,
        task: JoinHandle<()>,
    }
    struct Pending {
        id: String,
        reply: oneshot::Sender<Option<Vec<String>>>,
    }
    #[derive(Clone, Serialize)]
    struct PromptField {
        label: String,
        echo: bool,
    }
    #[derive(Clone, Serialize)]
    struct Challenge {
        id: String,
        kind: &'static str,
        title: String,
        message: String,
        prompts: Vec<PromptField>,
    }
    struct ActiveGuard(tauri::AppHandle);
    impl Drop for ActiveGuard {
        fn drop(&mut self) {
            let state = self.0.state::<NativeSshState>();
            state.busy.store(false, Ordering::SeqCst);
        }
    }

    fn ssh_config() -> Arc<client::Config> {
        Arc::new(client::Config {
            keepalive_interval: Some(Duration::from_secs(30)),
            keepalive_max: 3,
            ..client::Config::default()
        })
    }

    fn progress(app: &tauri::AppHandle, stage: &str) {
        let _ = app.emit("scviz-ssh-progress", stage);
    }

    fn clip(value: &str, length: usize) -> String {
        value.chars().take(length).collect()
    }

    async fn ask(
        app: &tauri::AppHandle,
        kind: &'static str,
        title: &str,
        message: &str,
        prompts: Vec<PromptField>,
    ) -> Result<Option<Vec<String>>, String> {
        if prompts.len() > 6 {
            return Err("The SSH server requested too many simultaneous responses.".into());
        }
        let id = Uuid::new_v4().to_string();
        let (tx, rx) = oneshot::channel();
        {
            let state = app.state::<NativeSshState>();
            let mut pending = state.pending.lock().map_err(|_| "SSH input state unavailable")?;
            if pending.is_some() {
                return Err("Another SSH authentication prompt is already open.".into());
            }
            *pending = Some(Pending { id: id.clone(), reply: tx });
        }
        let challenge = Challenge {
            id: id.clone(),
            kind,
            title: clip(title, 160),
            message: clip(message, 900),
            prompts,
        };
        if app.emit("scviz-ssh-challenge", challenge).is_err() {
            let state = app.state::<NativeSshState>();
            if let Ok(mut pending) = state.pending.lock() { pending.take(); }
            return Err("Unable to display the SSH sign-in dialog.".into());
        }
        let answer = timeout(REQUEST_TIMEOUT, rx).await;
        {
            let state = app.state::<NativeSshState>();
            let mut pending = state.pending.lock().map_err(|_| "SSH input state unavailable")?;
            if pending.as_ref().is_some_and(|item| item.id == id) {
                pending.take();
            }
        }
        match answer {
            Ok(Ok(values)) => Ok(values),
            Ok(Err(_)) => Err("SSH sign-in dialog was closed.".into()),
            Err(_) => Err("SSH sign-in dialog timed out after 90 seconds.".into()),
        }
    }

    #[tauri::command]
    pub fn native_ssh_reply(
        app: tauri::AppHandle,
        id: String,
        values: Option<Vec<String>>,
    ) -> Result<(), String> {
        if id.len() > 64 || values.as_ref().is_some_and(|fields| {
            fields.len() > 6 || fields.iter().any(|v| v.len() > 2048 || v.contains('\n') || v.contains('\r'))
        }) {
            return Err("Invalid SSH sign-in response.".into());
        }
        let state = app.state::<NativeSshState>();
        let mut pending = state.pending.lock().map_err(|_| "SSH input state unavailable")?;
        if pending.as_ref().is_none_or(|item| item.id != id) {
            return Err("The SSH challenge expired or was replaced.".into());
        }
        let reply = pending.take().ok_or("SSH challenge expired")?.reply;
        reply.send(values).map_err(|_| "SSH session was closed before the response arrived".into())
    }

    struct KnownHostHandler {
        app: tauri::AppHandle,
        host: String,
        failure: Arc<Mutex<Option<String>>>,
    }

    impl client::Handler for KnownHostHandler {
        type Error = russh::Error;
        async fn check_server_key(
            &mut self,
            key: &PublicKeyOrCertificate,
        ) -> Result<bool, Self::Error> {
            let PublicKeyOrCertificate::PublicKey { key, .. } = key else {
                self.fail("SSH host certificates are not supported in this pilot; ask the institution for an approved host-key policy.");
                return Ok(false);
            };
            match known_hosts::check_known_hosts(&self.host, 22, key) {
                Ok(true) => return Ok(true),
                Err(_) => {
                    self.fail("The HPC host key differs from the previously trusted key. Connection blocked; verify with your institution.");
                    return Ok(false);
                }
                Ok(false) => {}
            }
            let fingerprint = key.fingerprint(Default::default()).to_string();
            let challenge = format!(
                "New SSH server: {}:22\nKey algorithm: {}\nSHA256 fingerprint: {}\n\nCompare the fingerprint with an independent institution-approved source before accepting.",
                self.host, key.algorithm(), fingerprint
            );
            let accepted = matches!(
                ask(&self.app, "hostkey", "Verify the HPC server", &challenge, vec![]).await,
                Ok(Some(_))
            );
            if !accepted {
                self.fail("The HPC server host key was not approved.");
                return Ok(false);
            }
            if known_hosts::learn_known_hosts(&self.host, 22, key).is_err() {
                self.fail("Unable to save the approved SSH host key in known_hosts.");
                return Ok(false);
            }
            Ok(true)
        }
    }
    impl KnownHostHandler {
        fn fail(&self, message: &str) {
            if let Ok(mut failure) = self.failure.lock() {
                *failure = Some(message.into());
            }
        }
    }

    async fn password_login(
        app: &tauri::AppHandle,
        session: &mut client::Handle<KnownHostHandler>,
        username: &str,
        host: &str,
    ) -> Result<bool, String> {
        let answer = ask(
            app, "auth", "HPC password",
            &format!("Enter the institutional SSH password for {username}@{host}."),
            vec![PromptField { label: "Institutional password".into(), echo: false }],
        ).await?.ok_or("Authentication cancelled")?;
        let secret = answer.into_iter().next().ok_or("Password is required")?;
        progress(app, "Sending password to SSH server…");
        let result = timeout(SSH_TIMEOUT, session.authenticate_password(username.to_owned(), secret))
            .await.map_err(|_| "Password authentication timed out")?
            .map_err(|_| "Password authentication failed at the SSH protocol layer")?;
        Ok(result.success())
    }

    async fn keyboard_login(
        app: &tauri::AppHandle,
        session: &mut client::Handle<KnownHostHandler>,
        username: &str,
    ) -> Result<(bool, bool), String> {
        // Second return value indicates whether the server actually showed a challenge.
        let mut result = timeout(SSH_TIMEOUT, session.authenticate_keyboard_interactive_start(username.to_owned(), None))
            .await.map_err(|_| "Keyboard-interactive authentication timed out")?
            .map_err(|_| "Keyboard-interactive SSH negotiation failed")?;
        let mut challenged = false;
        for _round in 0..8 {
            match result {
                KeyboardInteractiveAuthResponse::Success => return Ok((true, challenged)),
                KeyboardInteractiveAuthResponse::Failure { partial_success, .. } => {
                    // Do not retry the same password after a genuine rejection.
                    return if partial_success {
                        Err("SSH accepted one authentication factor but requires another; that multi-method policy is not implemented in this probe.".into())
                    } else { Ok((false, challenged)) };
                }
                KeyboardInteractiveAuthResponse::InfoRequest { name, instructions, prompts } => {
                    if prompts.len() > 6 {
                        return Err("The SSH server requested more than six MFA responses.".into());
                    }
                    challenged |= !prompts.is_empty();
                    let responses = if prompts.is_empty() {
                        Vec::new()
                    } else {
                        let mut text = String::new();
                        if !name.trim().is_empty() { text.push_str(&name); text.push('\n'); }
                        if !instructions.trim().is_empty() { text.push_str(&instructions); }
                        if text.trim().is_empty() { text = "Respond to the HPC server's authentication challenge.".into(); }
                        let fields = prompts.into_iter().map(|p| PromptField {
                            label: clip(&p.prompt, 250), echo: p.echo
                        }).collect();
                        ask(app, "auth", "Institutional SSH verification", &text, fields).await?
                            .ok_or("Authentication cancelled")?
                    };
                    progress(app, "Processing institutional authentication response…");
                    result = timeout(SSH_TIMEOUT, session.authenticate_keyboard_interactive_respond(responses))
                        .await.map_err(|_| "MFA response timed out")?
                        .map_err(|_| "SSH server rejected the authentication exchange")?;
                }
            }
        }
        Err("The server requested too many authentication rounds.".into())
    }

    // Separate SSH command channels on ONE already authenticated connection.
    // No additional passwords or console prompt scraping for current/options.
    async fn read_remote(
        session: &client::Handle<KnownHostHandler>,
        command: String,
    ) -> Result<String, String> {
        read_remote_with_timeout(session, command, SSH_TIMEOUT).await
    }

    async fn read_remote_with_timeout(
        session: &client::Handle<KnownHostHandler>,
        command: String,
        command_timeout: Duration,
    ) -> Result<String, String> {
        let mut channel = timeout(SSH_TIMEOUT, session.channel_open_session())
            .await.map_err(|_| "Timed out opening a remote SSH channel")?
            .map_err(|_| "The HPC server refused a command channel")?;
        channel.exec(true, command.into_bytes())
            .await.map_err(|_| "The HPC server refused the remote command")?;
        let (exit, bytes) = timeout(command_timeout, async {
            let mut stdout = Vec::new();
            let mut exit = None;
            while let Some(message) = channel.wait().await {
                match message {
                    ChannelMsg::Data { data } => {
                        if stdout.len().saturating_add(data.len()) > 32768 {
                            return Err("The HPC command returned unexpectedly large output".to_string());
                        }
                        stdout.extend_from_slice(&data);
                    }
                    ChannelMsg::ExitStatus { exit_status } => exit = Some(exit_status),
                    _ => {} // Do not relay any untrusted stderr or server banners into the UI.
                }
            }
            Ok((exit, stdout))
        }).await.map_err(|_| format!("HPC command did not complete within {} seconds", command_timeout.as_secs()))??;
        if exit != Some(0) {
            return Err("The shared scVizIt HPC helper returned an error. Check its central installation and your HPC account permissions.".into());
        }
        String::from_utf8(bytes).map_err(|_| "HPC returned invalid UTF-8 command output".into())
    }

    fn clear_cached_login(app: &tauri::AppHandle) {
        if let Ok(mut cached) = app.state::<NativeSshState>().login.lock() {
            cached.take();
        }
    }

    async fn cached_login(
        app: &tauri::AppHandle,
        username: &str,
    ) -> Result<Arc<client::Handle<KnownHostHandler>>, String> {
        {
            let state = app.state::<NativeSshState>();
            let cached = state.login.lock().map_err(|_| "SSH connection state unavailable")?;
            if let Some(entry) = cached.as_ref().filter(|entry| entry.username == username && !entry.ssh.is_closed()) {
                return Ok(Arc::clone(&entry.ssh));
            }
        }
        let ssh = Arc::new(connect_authenticated(app, username).await?);
        let state = app.state::<NativeSshState>();
        let mut cached = state.login.lock().map_err(|_| "SSH connection state unavailable")?;
        *cached = Some(CachedLogin { username: username.to_owned(), ssh: Arc::clone(&ssh) });
        Ok(ssh)
    }

    async fn authenticate_session(
        app: &tauri::AppHandle,
        session: &mut client::Handle<KnownHostHandler>,
        username: &str,
        host: &str,
    ) -> Result<(), String> {
        progress(app, "SSH connected. Checking allowed authentication methods…");
        let none_result = timeout(SSH_TIMEOUT, session.authenticate_none(username.to_owned()))
            .await.map_err(|_| "SSH authentication negotiation timed out")?
            .map_err(|_| "SSH server did not advertise authentication methods")?;
        let authenticated = match none_result {
            AuthResult::Success => true,
            AuthResult::Failure { remaining_methods, .. } => {
                let keyboard = remaining_methods.contains(&MethodKind::KeyboardInteractive);
                let password = remaining_methods.contains(&MethodKind::Password);
                if keyboard {
                    progress(app, "Requesting institutional password/MFA challenge…");
                    let (success, challenged) = keyboard_login(app, session, username).await?;
                    if success { true }
                    else if !challenged && password {
                        password_login(app, session, username, host).await?
                    } else { false }
                } else if password {
                    password_login(app, session, username, host).await?
                } else {
                    return Err(format!(
                        "SSH at {host} requires an authentication mechanism other than password/MFA. Ask the HPC administrator about approved methods."
                    ));
                }
            }
        };
        if !authenticated {
            return Err("The SSH server rejected your credentials. No password was saved.".into());
        }
        Ok(())
    }

    async fn connect_authenticated(
        app: &tauri::AppHandle,
        username: &str,
    ) -> Result<client::Handle<KnownHostHandler>, String> {
        let host = "nucleus.biohpc.swmed.edu".to_string();
        let host_failure = Arc::new(Mutex::new(None));
        let handler = KnownHostHandler { app: app.clone(), host: host.clone(), failure: host_failure.clone() };
        progress(app, "Connecting to the verified institutional SSH server…");
        let config = ssh_config();
        let connected = timeout(CONNECT_TIMEOUT, client::connect(config, (host.as_str(), 22), handler))
            .await.map_err(|_| "Timed out connecting or verifying the HPC server")?;
        let mut session = match connected {
            Ok(session) => session,
            Err(_) => {
                let reason = host_failure.lock().ok().and_then(|guard| guard.clone());
                return Err(reason.unwrap_or_else(|| "Cannot negotiate SSH connection. Check network/VPN and server SSH compatibility.".into()));
            }
        };
        authenticate_session(app, &mut session, username, &host).await?;
        Ok(session)
    }

    async fn connect_compute(
        app: &tauri::AppHandle,
        login: &client::Handle<KnownHostHandler>,
        username: &str,
        node: &str,
    ) -> Result<client::Handle<KnownHostHandler>, String> {
        if !valid_hostname(node) {
            return Err("Invalid compute hostname provided by HPC".into());
        }
        progress(app, "Opening SSH connection to the allocated compute node through the login node…");
        let channel = timeout(SSH_TIMEOUT,
            login.channel_open_direct_tcpip(node.to_owned(), 22, "127.0.0.1", 0))
            .await.map_err(|_| "Timeout opening the compute-node SSH hop")?
            .map_err(|_| "The HPC login node cannot reach the allocated node's SSH service. Verify that SSH jump forwarding is permitted.")?;
        let failure = Arc::new(Mutex::new(None));
        let handler = KnownHostHandler { app: app.clone(), host: node.to_owned(), failure: Arc::clone(&failure) };
        let stream = channel.into_stream();
        let connected = timeout(CONNECT_TIMEOUT,
            client::connect_stream(ssh_config(), stream, handler))
            .await.map_err(|_| "Timed out negotiating compute-node SSH or verifying its host key")?;
        let mut compute = match connected {
            Ok(ssh) => ssh,
            Err(_) => {
                let reason = failure.lock().ok().and_then(|guard| guard.clone());
                return Err(reason.unwrap_or_else(|| "Cannot establish the compute-node SSH hop".into()));
            }
        };
        authenticate_session(app, &mut compute, username, node).await?;
        Ok(compute)
    }

    pub fn stop_native_tunnel(app: &tauri::AppHandle) {
        let state = app.state::<NativeSshState>();
        // Extract the tunnel while holding the mutex, then drop the guard
        // before aborting its async task.  The completed match expression
        // avoids an E0597 temporary lifetime at the end of this function.
        let tunnel = match state.tunnel.lock() {
            Ok(mut guard) => guard.take(),
            Err(_) => return,
        };
        if let Some(tunnel) = tunnel {
            tunnel.task.abort();
        }
    }


fn valid_hostname(s:&str)->bool {
    !s.is_empty() && s.len()<=253 && !s.starts_with('-') &&
    s.bytes().all(|c| c.is_ascii_alphanumeric() || b".-".contains(&c))
}
fn digits(s:&str)->bool { !s.is_empty() && s.len()<=18 && s.bytes().all(|c|c.is_ascii_digit()) }
fn valid_socket(s:&str,start:&str,end:&str)->bool {
    s.strip_prefix(start).and_then(|x|x.strip_suffix(end)).is_some_and(|x|
        !x.is_empty() && x.len()<=32 && x.bytes().all(|c|c.is_ascii_alphanumeric()))
}
fn request(action:&str,resources:&str,job:&str)->Result<String,String>{
    match action {
        "start"=>{
            let parts:Vec<_>=resources.split(':').collect();
            if let [q,m,c]=parts.as_slice(){
                if !q.is_empty() && q.len()<=64 && q.bytes().all(|b|b.is_ascii_alphanumeric()||b"_-".contains(&b))
                    && matches!(*m,"64G"|"128G"|"192G"|"256G"|"320G"|"384G"|"448G")
                    && matches!(*c,"1"|"2"|"3"|"4"|"8"|"12"|"16"){
                    return Ok(format!("managed {q} {m} {c}"))
                }
            }
            Err("Invalid resource selection".into())
        },
        "end" if digits(job)=>Ok(format!("end {job}")),
        "connect"|"status"|"open"|"direct"=>Ok("status".into()),
        _=>Err("Invalid session operation".into())
    }
}
type Handle=Arc<client::Handle<KnownHostHandler>>;
async fn forward(app:&tauri::AppHandle,login:Handle,user:&str,node:&str,socket:&str,direct:bool,key:String,id:&str)->Result<String,String>{
    let mut heartbeat=None;
    let (server,path)=if direct {
        (Arc::new(connect_compute(app,&login,user,node).await?),socket.to_string())
    } else {
        let mut ch=timeout(SSH_TIMEOUT,login.channel_open_session()).await.map_err(|_|"Relay timed out")?
            .map_err(|_|"Cannot open relay channel")?;
        let command=format!("bash -c '{}' scvizit '{}@{}' '{}'",include_str!("relay.sh"),user,node,socket);
        ch.exec(true,command.into_bytes()).await.map_err(|_|"Cannot start BioHPC relay")?;
        let mut reader=BufReader::new(ch.into_stream());
        let mut line=String::new();
        timeout(SSH_TIMEOUT,reader.read_line(&mut line)).await.map_err(|_|"Relay timed out")?
            .map_err(|_|"Cannot read relay response")?;
        let path=line.trim().strip_prefix("SV_RELAY ").ok_or("BioHPC relay unavailable. Try separate compute-node sign-in.")?;
        if !valid_socket(path,"/tmp/scvizit-hop.","/route"){return Err("Unexpected relay path".into())}
        heartbeat=Some(reader.into_inner());
        (login.clone(),path.to_string())
    };
    let mut probe=timeout(SSH_TIMEOUT,server.channel_open_direct_streamlocal(path.clone())).await
        .map_err(|_|"Connection timed out")?.map_err(|_|"Socket unavailable. Check job status.")?.into_stream();
    timeout(SSH_TIMEOUT,async {
        probe.write_all(b"GET / HTTP/1.1\r\nHost: 127.0.0.1\r\nConnection: close\r\n\r\n").await?;
        let mut first=String::new();
        BufReader::new(probe).read_line(&mut first).await?;
        Ok::<_,std::io::Error>(first)
    }).await.map_err(|_|"Shiny startup timed out")?.map_err(|_|"Shiny did not answer")?
        .split_whitespace().nth(1).filter(|x|*x=="200").ok_or("Shiny is not ready yet")?;
    let listener=TcpListener::bind(LOOPBACK_BIND).await.map_err(|_|"Cannot bind local port")?;
    let port=listener.local_addr().map_err(|_|"Cannot determine local port")?.port().to_string();
    let conn=server.clone();
    let task=tokio::spawn(async move{
        let _login=login;
        let mut clients=JoinSet::new();
        let mut tick=tokio::time::interval(Duration::from_secs(8));
        loop {
            tokio::select!{
                _=tick.tick()=>{
                    if conn.is_closed(){break}
                    if let Some(ref mut stream)=heartbeat {
                        if stream.write_all(b"keep\n").await.is_err(){break}
                    }
                }
                accepted=listener.accept()=>{
                    let Ok((mut browser,_))=accepted else{break};
                    let connection=conn.clone();
                    let target=path.clone();
                    clients.spawn(async move{
                        if let Ok(Ok(channel))=timeout(SSH_TIMEOUT,connection.channel_open_direct_streamlocal(target)).await{
                            let mut stream=channel.into_stream();
                            let _=copy_bidirectional(&mut browser,&mut stream).await;
                        }
                    });
                }
                _=clients.join_next(),if !clients.is_empty()=>{}
            }
        }
    });
    let state=app.state::<NativeSshState>();
    *state.tunnel.lock().map_err(|_|"Tunnel state error")?=Some(NativeTunnel{
        session_id:key,job_id:id.into(),url:port.clone(),compute:server,task
    });
    Ok(port)
}

#[tauri::command]
async fn session(app:tauri::AppHandle,action:String,user:String,job:String,resources:String)->Result<String,String>{
    let state=app.state::<NativeSshState>();
    if state.busy.swap(true,Ordering::SeqCst){return Err("Operation in progress".into())}
    let _guard=ActiveGuard(app.clone());
    if action=="disconnect"{
        crate::track(&user,"OFF");stop_native_tunnel(&app);clear_cached_login(&app);return Ok("OFF".into())
    }
    if !(2..=32).contains(&user.len()) || !user.as_bytes()[0].is_ascii_alphabetic() ||
        !user.bytes().all(|b|b.is_ascii_alphanumeric()||b"_-".contains(&b)){return Err("Invalid username".into())}
    let req=request(&action,&resources,&job)?;
    let login=cached_login(&app,&user).await?;
    let output=read_remote(&login,format!("{} {}",crate::HELPER,req)).await?;
    let mut rows=output.lines().filter_map(|s|s.strip_prefix("SV3 "));
    let row=rows.next().ok_or("No scVizIt status returned")?;
    if rows.next().is_some(){return Err("Ambiguous response".into())}
    let fields:Vec<_>=row.split_whitespace().collect();
    if fields.len()<2{return Err("Malformed response".into())}
    let phase=fields[0];let id=fields[1];
    if phase!="IDLE" && !digits(id){return Err("Invalid session ID".into())}
    crate::track(&user,row);
    if phase!="READY"{
        stop_native_tunnel(&app);
        return Ok(row.to_owned())
    }
    if fields.len()!=7 || !digits(id) || !valid_hostname(fields[2]) || !valid_socket(fields[3],"/tmp/scvizit.","/app.sock"){
        return Err("Invalid node or socket".into())
    }
    let node=fields[2];let socket=fields[3];let allocation=fields[4..].join(" ");
    let opening=matches!(action.as_str(),"open"|"direct");
    if opening && job!=id{return Err("Job changed. Refresh first.".into())}
    let key=format!("{user}:{id}:{node}:{socket}");
    let current={
        let locked=state.tunnel.lock().map_err(|_|"Tunnel state error")?;
        locked.as_ref().filter(|t| t.job_id==id && t.session_id==key && !t.task.is_finished() && !t.compute.is_closed()).map(|t|t.url.clone())
    };
    let port=if let Some(p)=current.filter(|_|action!="direct"){p}else{
        stop_native_tunnel(&app);
        if !opening{return Ok(format!("READY {id} {node} - {allocation}"))}
        forward(&app,login,&user,node,socket,action=="direct",key,id).await?
    };
    if opening {open::that(format!("http://127.0.0.1:{port}/")).map_err(|_|"Could not open browser")?;}
    Ok(format!("OPEN {id} {node} {port} {allocation}"))
}
pub async fn pulse(app:&tauri::AppHandle,user:&str,id:&str)->bool{
    let state=app.state::<NativeSshState>();
    let login=state.login.lock().ok().and_then(|x|x.as_ref()
        .filter(|entry|entry.username==user).map(|entry|entry.ssh.clone()));
    let Some(login)=login else{return false};
    read_remote(&login,format!("{} pulse {id}",crate::HELPER)).await
        .is_ok_and(|s|s.trim()==format!("SV3 PULSE {id}"))
}
pub fn launch(){
    let app=tauri::Builder::default().manage(NativeSshState::default())
      .invoke_handler(tauri::generate_handler![session,native_ssh_reply,crate::finish_quit])
      .on_window_event(|w,e|if let tauri::WindowEvent::Destroyed=e{
          stop_native_tunnel(w.app_handle());clear_cached_login(w.app_handle());
      }).build(tauri::generate_context!()).expect("scVizIt Launcher");
    crate::heartbeat(app.handle().clone());
    app.run(|handle,event|crate::close_event(handle,&event));
}
#[cfg(test)]
mod tests{
    use super::*;
    #[test] fn validation(){
        assert!(request("start","512GB:384G:16","").is_ok());
        assert!(request("start","512GB:384G:32","").is_err());
        assert!(request("end","","OTHER").is_err());
        assert!(!valid_socket("/tmp/scvizit../bad/app.sock","/tmp/scvizit.","/app.sock"));
    }
}
