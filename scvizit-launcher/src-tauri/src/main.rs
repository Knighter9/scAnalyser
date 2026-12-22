#![cfg_attr(all(windows,not(debug_assertions)),windows_subsystem="windows")]
#[cfg(target_os="macos")] mod mac;
#[cfg(not(target_os="macos"))] mod native;
fn main(){
    #[cfg(target_os="macos")] mac::launch();
    #[cfg(not(target_os="macos"))] native::launch();
}

// Site configuration for the UTSW desktop client.
const HELPER: &str = "/archive/CRI/Morrison_lab/shared/software/scVizIt/bin/scvizit_v3.sh";
