#![cfg_attr(all(windows,not(debug_assertions)),windows_subsystem="windows")]
#[cfg(target_os="macos")] mod mac;
#[cfg(not(target_os="macos"))] mod native;
fn main(){
    #[cfg(target_os="macos")] mac::launch();
    #[cfg(not(target_os="macos"))] native::launch();
}

fn helper_path(raw:&str)->Result<&str,String>{
    if raw.starts_with('/') && raw.ends_with("/bin/scvizit_v3.sh") && raw.len()<=480
        && !raw.contains("..") && raw.bytes().all(|b| b.is_ascii_alphanumeric()||b"/.-_".contains(&b)){
        Ok(raw)
    } else {Err("Use the absolute scVizIt helper path from your lab.".into())}
}
