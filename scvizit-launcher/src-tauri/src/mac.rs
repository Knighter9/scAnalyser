use std::{fs,os::unix::fs::PermissionsExt,process::{Command,Stdio},sync::{Arc,Mutex}};
use tauri::Manager;
type Shared = Arc<Mutex<tempfile::TempDir>>;

fn run(dir:&std::path::Path, action:&str,user:&str,job:&str,resources:&str)->Result<String,String>{
    let result=Command::new("/bin/bash")
        .env("SCVIZIT_HELPER",crate::HELPER).env_remove("BASH_ENV").env("PATH","/usr/bin:/bin:/usr/sbin:/sbin")
        .arg(dir.join("session.sh")).arg(dir).args([action,user,job,resources])
        .stdin(Stdio::null()).output().map_err(|e|e.to_string())?;
    if !result.status.success(){
        let msg=String::from_utf8_lossy(&result.stderr);
        return Err(if msg.trim().is_empty() {"SSH operation failed. Check your VPN and sign-in.".into()}
                    else {msg.trim().chars().take(650).collect()})
    }
    let response=String::from_utf8_lossy(&result.stdout).trim().to_owned();
    if (action=="open" || action=="direct") && response.starts_with("OPEN "){
        let port=response.split_whitespace().nth(3).and_then(|x|x.parse::<u16>().ok())
            .filter(|p| (20000..50000).contains(p)).ok_or("Invalid tunnel port")?;
        let status=Command::new("/usr/bin/open").arg(format!("http://127.0.0.1:{port}/"))
            .status().map_err(|e|e.to_string())?;
        if !status.success(){return Err("Unable to open your default browser.".into())}
    }
    Ok(response)
}

#[tauri::command]
async fn session(action:String,user:String,job:String,resources:String,state:tauri::State<'_,Shared>)->Result<String,String>{
    if !matches!(action.as_str(),"connect"|"status"|"start"|"open"|"direct"|"end"|"disconnect"){
        return Err("Unknown action".into())
    }
    let shared=state.inner().clone();
    tauri::async_runtime::spawn_blocking(move||{
        let dir=shared.lock().map_err(|_|"Session lock failed".to_string())?;
        let row=run(dir.path(),&action,&user,&job,&resources)?;
        crate::track(&user,&row);
        Ok::<String,String>(row)
    }).await.map_err(|e|e.to_string())?
}
pub fn pulse(app:&tauri::AppHandle,user:&str,id:&str)->bool{
    let state=app.state::<Shared>();
    let Ok(dir)=state.lock() else{return false};
    run(dir.path(),"pulse",user,id,"").is_ok_and(|s|s==format!("SV3 PULSE {id}"))
}
pub fn launch(){
    let dir=tempfile::Builder::new().prefix("sv-").tempdir_in("/tmp").expect("private directory");
    fs::set_permissions(dir.path(),fs::Permissions::from_mode(0o700)).unwrap();
    fs::write(dir.path().join("session.sh"),include_str!("session.sh")).unwrap();
    let ask=dir.path().join("ask");
    fs::write(&ask,include_str!("ask")).unwrap();
    fs::set_permissions(ask,fs::Permissions::from_mode(0o700)).unwrap();
    let state:Shared=Arc::new(Mutex::new(dir));
    let app=tauri::Builder::default().manage(state)
        .invoke_handler(tauri::generate_handler![session,crate::finish_quit])
        .build(tauri::generate_context!()).expect("scVizIt Launcher");
    crate::heartbeat(app.handle().clone());
    app.run(|handle,event|{
        crate::close_event(handle,&event);
        if let tauri::RunEvent::Exit=event {
            let state=handle.state::<Shared>();
            if let Ok(dir)=state.lock(){
                let _=run(dir.path(),"disconnect","exit","","");
                let _=fs::remove_dir_all(dir.path());
            };
        }
    });
}
