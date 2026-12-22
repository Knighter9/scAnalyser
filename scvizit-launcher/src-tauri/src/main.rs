#![cfg_attr(all(windows,not(debug_assertions)),windows_subsystem="windows")]
#[cfg(target_os="macos")] mod mac;
#[cfg(not(target_os="macos"))] mod native;
fn main(){
    #[cfg(target_os="macos")] mac::launch();
    #[cfg(not(target_os="macos"))] native::launch();
}

// Site configuration for the UTSW desktop client.
const HELPER: &str = "/archive/CRI/Morrison_lab/shared/software/scVizIt/bin/scvizit_v3.sh";

use tauri::Manager;
use std::sync::Mutex;

static CURRENT: Mutex<Option<(String,String)>> = Mutex::new(None);
fn track(user:&str, row:&str) {
    let mut parts=row.split_whitespace();
    let phase=parts.next().unwrap_or("");
    let id=parts.next().unwrap_or("");
    if let Ok(mut current)=CURRENT.lock() {
        *current=if !matches!(phase,"OFF"|"IDLE"|"STOPPING"|"COMPLETING")
            && !id.is_empty() && id.len()<=18 && id.bytes().all(|c|c.is_ascii_digit()){
            Some((user.to_owned(),id.to_owned()))
        }else{None};
    }
}

fn heartbeat(app:tauri::AppHandle){
    std::thread::spawn(move||loop{
        std::thread::sleep(std::time::Duration::from_secs(45));
        let Some((user,id))=CURRENT.lock().ok().and_then(|x|x.clone()) else {continue};
        #[cfg(target_os="macos")]
        let ok=mac::pulse(&app,&user,&id);
        #[cfg(not(target_os="macos"))]
        let ok=tauri::async_runtime::block_on(native::pulse(&app,&user,&id));
        if let Some(window)=app.get_webview_window("main"){
            let _=window.eval(format!("window.leaseStatus?.('{id}',{ok})"));
        }
    });
}

#[tauri::command]
fn finish_quit(app:tauri::AppHandle){
    app.exit(0);
}
fn close_event(handle:&tauri::AppHandle,event:&tauri::RunEvent){
    match event {
        tauri::RunEvent::WindowEvent{event:tauri::WindowEvent::CloseRequested{api,..},..}=>api.prevent_close(),
        tauri::RunEvent::ExitRequested{code:None,api,..}=>api.prevent_exit(),
        _=>return,
    }
    if let Some(w)=handle.get_webview_window("main"){
        let _=w.show();
        let _=w.set_focus();
        let _=w.eval("window.requestQuit?.()");
    }
}
