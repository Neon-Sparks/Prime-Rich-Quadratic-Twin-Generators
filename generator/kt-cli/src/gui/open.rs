//! Opening the window: on Windows Microsoft Edge in app mode (its own window, no address bar, its own taskbar
//! entry) when Edge is found, else the default browser; on Linux the default browser through `xdg-open`; on macOS
//! `open`. Edge is looked for in the folders the system names (Program Files, the user's local application data),
//! never at a fixed user path, and then in the system's list of application paths.

use std::path::PathBuf;
use std::process::{Command, Stdio};

/// The places Edge is installed, from the values of the environment variables `ProgramFiles(x86)`,
/// `ProgramFiles` and `LOCALAPPDATA` (`env` gives each one's value, if set).
pub fn edge_candidates(env: &dyn Fn(&str) -> Option<String>) -> Vec<PathBuf> {
    ["ProgramFiles(x86)", "ProgramFiles", "LOCALAPPDATA"]
        .iter()
        .filter_map(|v| env(v).filter(|s| !s.is_empty()))
        .map(|base| PathBuf::from(base).join("Microsoft").join("Edge").join("Application").join("msedge.exe"))
        .collect()
}

/// The path of `msedge.exe` from the output of `reg query "...\App Paths\msedge.exe" /ve`: the text after
/// `REG_SZ` on the line of the default value.
pub fn edge_from_reg_output(out: &str) -> Option<PathBuf> {
    out.lines().find_map(|l| l.split_once("REG_SZ").map(|(_, p)| p.trim().trim_matches('"').to_string())).filter(|p| !p.is_empty()).map(PathBuf::from)
}

/// The arguments that open `url` in Edge's app mode.
pub fn edge_args(url: &str) -> Vec<String> {
    vec![format!("--app={url}")]
}

#[cfg(windows)]
fn find_edge() -> Option<PathBuf> {
    if let Some(p) = edge_candidates(&|v| std::env::var(v).ok()).into_iter().find(|p| p.is_file()) {
        return Some(p);
    }
    for hive in ["HKLM", "HKCU"] {
        let key = format!(r"{hive}\SOFTWARE\Microsoft\Windows\CurrentVersion\App Paths\msedge.exe");
        let out = super::quiet(Command::new("reg").args(["query", &key, "/ve"])).output().ok()?;
        if let Some(p) = edge_from_reg_output(&String::from_utf8_lossy(&out.stdout)).filter(|p| p.is_file()) {
            return Some(p);
        }
    }
    None
}

/// Opens `url` as described in the module notes. Returns how it was opened, for the line `kt gui` prints.
pub fn open(url: &str) -> Result<&'static str, String> {
    let spawn = |c: &mut Command| c.stdin(Stdio::null()).stdout(Stdio::null()).stderr(Stdio::null()).spawn().map(|_| ());
    #[cfg(windows)]
    {
        if let Some(edge) = find_edge() {
            if spawn(Command::new(edge).args(edge_args(url))).is_ok() {
                return Ok("in its own Microsoft Edge window");
            }
        }
        spawn(super::quiet(Command::new("rundll32").args(["url.dll,FileProtocolHandler", url])))
            .map(|_| "in the default browser")
            .map_err(|e| format!("could not open a browser ({e})"))
    }
    #[cfg(target_os = "macos")]
    {
        spawn(Command::new("open").arg(url)).map(|_| "in the default browser").map_err(|e| format!("could not open a browser ({e})"))
    }
    #[cfg(all(unix, not(target_os = "macos")))]
    {
        spawn(Command::new("xdg-open").arg(url)).map(|_| "in the default browser").map_err(|e| format!("could not run xdg-open ({e})"))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn edge_is_looked_for_in_the_folders_the_system_names() {
        let env = |v: &str| match v {
            "ProgramFiles(x86)" => Some("X86".to_string()),
            "ProgramFiles" => Some(String::new()),
            "LOCALAPPDATA" => Some("Local".to_string()),
            _ => None,
        };
        let c = edge_candidates(&env);
        let want = |b: &str| PathBuf::from(b).join("Microsoft").join("Edge").join("Application").join("msedge.exe");
        assert_eq!(c, vec![want("X86"), want("Local")]);
        assert!(edge_candidates(&|_| None).is_empty());
    }

    #[test]
    fn edge_path_from_the_registry_answer() {
        let out = "\r\nHKEY_LOCAL_MACHINE\\SOFTWARE\\...\\msedge.exe\r\n    (Default)    REG_SZ    C:\\Edge\\msedge.exe\r\n\r\n";
        assert_eq!(edge_from_reg_output(out), Some(PathBuf::from("C:\\Edge\\msedge.exe")));
        assert_eq!(edge_from_reg_output("ERROR: not found"), None);
    }

    #[test]
    fn app_mode_argument() {
        assert_eq!(edge_args("http://127.0.0.1:5/?t=x"), vec!["--app=http://127.0.0.1:5/?t=x".to_string()]);
    }
}
