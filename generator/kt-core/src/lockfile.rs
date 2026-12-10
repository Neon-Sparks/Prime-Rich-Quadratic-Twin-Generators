//! The holder of a hunt's lock file `<results>/<tag>.lock`, and whether that holder is still running.
//!
//! **Contents.** The lock file is one JSON object: `{"program": "kt", "host": <computer name>, "pid": <process id>,
//! "started_utc": "2026-12-11T10:42:00Z", "started_unix": <seconds since 1970 as a number>}`, written when the hunt
//! takes the lock. A lock file in any other form (one written by a `kt` older than this format, or by hand) has no
//! holder that can be read, and is treated as held.
//!
//! **Stale locks.** A lock is stale when it was written on this computer (same host name) and its process is no
//! longer running: either no process of that id exists, or the process of that id was started more than
//! [`REUSE_MARGIN`] seconds after the lock was written (the id has been given to another program since). A stale
//! lock is taken over by the next run of its tag (see `TagLock` in [`crate::search`]). A lock written on another
//! computer cannot be judged from here and is always treated as held. Where this program cannot tell whether a
//! process runs (a system other than Windows and Linux), the lock is treated as held.

use serde::{Deserialize, Serialize};
use std::path::Path;

/// Seconds by which a process may seem to have started after the lock it wrote (clocks read at different moments,
/// rounding of the system's times); a process started later than that is another program with a reused id.
pub const REUSE_MARGIN: f64 = 5.0;

/// The holder recorded in a lock file.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Holder {
    pub program: String,
    /// The computer's name ([`host_name`]).
    pub host: String,
    pub pid: u32,
    pub started_utc: String,
    /// The same moment as seconds since 1970-01-01 UTC.
    pub started_unix: f64,
}

impl Holder {
    /// The holder for this process, now.
    pub fn this_process() -> Holder {
        Holder {
            program: "kt".into(),
            host: host_name(),
            pid: std::process::id(),
            started_utc: crate::proof::utc_now(),
            started_unix: unix_now(),
        }
    }

    /// "process 1234 on PC-NAME, started 2026-12-11T10:42:00Z".
    pub fn describe(&self) -> String {
        format!("process {} on {}, started {}", self.pid, self.host, self.started_utc)
    }
}

/// What a lock file says about its tag.
#[derive(Clone, Debug, PartialEq)]
pub enum LockState {
    /// No lock file.
    Free,
    /// Held by a process that runs on this computer.
    Live(Holder),
    /// Written on this computer by a process that no longer runs.
    Stale(Holder),
    /// Written on another computer.
    Elsewhere(Holder),
    /// A lock file whose holder cannot be read (its text is given).
    Unknown(String),
}

/// Seconds since 1970-01-01 UTC.
pub fn unix_now() -> f64 {
    std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_secs_f64()).unwrap_or(0.0)
}

/// The computer's name: COMPUTERNAME on Windows; HOSTNAME, else /etc/hostname, elsewhere; "unknown" when none is
/// found. Compared as given (Windows gives it in capitals).
pub fn host_name() -> String {
    let from_env = |k: &str| std::env::var(k).ok().map(|s| s.trim().to_string()).filter(|s| !s.is_empty());
    if cfg!(windows) {
        if let Some(h) = from_env("COMPUTERNAME") {
            return h;
        }
    }
    from_env("HOSTNAME")
        .or_else(|| std::fs::read_to_string("/etc/hostname").ok().map(|s| s.trim().to_string()).filter(|s| !s.is_empty()))
        .unwrap_or_else(|| "unknown".into())
}

/// The state of the lock file at `path`.
pub fn lock_state(path: &Path) -> LockState {
    let text = match std::fs::read_to_string(path) {
        Ok(t) => t,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => return LockState::Free,
        Err(e) => return LockState::Unknown(format!("unreadable: {e}")),
    };
    let Ok(h) = serde_json::from_str::<Holder>(&text) else {
        return LockState::Unknown(text.trim().to_string());
    };
    if h.host != host_name() {
        return LockState::Elsewhere(h);
    }
    match process_started(h.pid) {
        Some(None) => LockState::Stale(h),
        Some(Some(started)) if started > h.started_unix + REUSE_MARGIN => LockState::Stale(h),
        _ => LockState::Live(h),
    }
}

/// Whether process `pid` runs, and when it started: None if this cannot be told here; Some(None) if no such process
/// runs; Some(Some(t)) if it runs, started at t seconds since 1970 (or at 0 when its start cannot be read).
pub fn process_started(pid: u32) -> Option<Option<f64>> {
    imp::process_started(pid)
}

#[cfg(windows)]
#[allow(unsafe_code)]
mod imp {
    use windows_sys::Win32::Foundation::{CloseHandle, GetLastError, ERROR_ACCESS_DENIED, FILETIME, STILL_ACTIVE};
    use windows_sys::Win32::System::Threading::{
        GetExitCodeProcess, GetProcessTimes, OpenProcess, PROCESS_QUERY_LIMITED_INFORMATION,
    };

    /// FILETIME (100 ns since 1601-01-01) as seconds since 1970-01-01.
    fn unix_of(ft: &FILETIME) -> f64 {
        let t = (u64::from(ft.dwHighDateTime) << 32) | u64::from(ft.dwLowDateTime);
        t as f64 / 1e7 - 11_644_473_600.0
    }

    pub fn process_started(pid: u32) -> Option<Option<f64>> {
        // SAFETY: OpenProcess takes plain values and returns a handle or null; the handle is used only in the calls
        // below, with pointers to local values that live through each call, and is closed once.
        unsafe {
            let h = OpenProcess(PROCESS_QUERY_LIMITED_INFORMATION, 0, pid);
            if h.is_null() {
                // A process of another user (or a protected one) exists but may not be opened.
                return if GetLastError() == ERROR_ACCESS_DENIED { Some(Some(0.0)) } else { Some(None) };
            }
            let mut code = 0u32;
            let alive = GetExitCodeProcess(h, &mut code) != 0 && code == STILL_ACTIVE as u32;
            let zero = FILETIME { dwLowDateTime: 0, dwHighDateTime: 0 };
            let (mut created, mut exited, mut kernel, mut user) = (zero, zero, zero, zero);
            let times = GetProcessTimes(h, &mut created, &mut exited, &mut kernel, &mut user) != 0;
            CloseHandle(h);
            if !alive {
                return Some(None);
            }
            Some(Some(if times { unix_of(&created) } else { 0.0 }))
        }
    }
}

#[cfg(target_os = "linux")]
mod imp {
    /// From /proc: the process's directory, and its start (field 22 of /proc/<pid>/stat, in clock ticks after the
    /// boot time `btime` of /proc/stat; 100 ticks per second, the value on every Linux system in use).
    pub fn process_started(pid: u32) -> Option<Option<f64>> {
        let stat = match std::fs::read_to_string(format!("/proc/{pid}/stat")) {
            Ok(s) => s,
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Some(None),
            Err(_) => return None,
        };
        // The name (field 2) is in parentheses and may hold spaces: count the fields after its last ')'.
        let after = stat.rsplit_once(')').map(|(_, a)| a).unwrap_or("");
        let fields: Vec<&str> = after.split_whitespace().collect();
        // fields[0] is field 3 (the state): a zombie has ended.
        if fields.first() == Some(&"Z") {
            return Some(None);
        }
        let ticks: Option<f64> = fields.get(19).and_then(|s| s.parse().ok());
        let btime: Option<f64> = std::fs::read_to_string("/proc/stat")
            .ok()
            .and_then(|s| s.lines().find_map(|l| l.strip_prefix("btime ").and_then(|v| v.trim().parse().ok())));
        Some(Some(match (ticks, btime) {
            (Some(t), Some(b)) => b + t / 100.0,
            _ => 0.0,
        }))
    }
}

#[cfg(not(any(windows, target_os = "linux")))]
mod imp {
    pub fn process_started(_pid: u32) -> Option<Option<f64>> {
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// This process runs and started before now; a process that has ended does not run.
    #[test]
    fn process_checks() {
        let me = process_started(std::process::id()).expect("Windows and Linux can tell");
        let started = me.expect("this process runs");
        assert!(started <= unix_now() + 1.0, "{started}");
        let mut child = std::process::Command::new(std::env::current_exe().unwrap()).arg("--list").stdout(std::process::Stdio::null()).spawn().unwrap();
        let pid = child.id();
        child.wait().unwrap();
        assert_eq!(process_started(pid), Some(None), "an ended process");
    }

    /// The states: free, live (this process), stale (an ended process, or a live id started after the lock was
    /// written), elsewhere (another host), unknown (old text).
    #[test]
    fn lock_states() {
        let dir = std::env::temp_dir().join(format!("kt_lockfile_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("t.lock");
        let _ = std::fs::remove_file(&path);
        assert_eq!(lock_state(&path), LockState::Free);
        let me = Holder::this_process();
        let write = |h: &Holder| std::fs::write(&path, serde_json::to_string(h).unwrap()).unwrap();
        write(&me);
        assert_eq!(lock_state(&path), LockState::Live(me.clone()));
        let mut reused = me.clone();
        reused.started_unix = 1000.0;
        write(&reused);
        assert_eq!(lock_state(&path), LockState::Stale(reused));
        let mut child = std::process::Command::new(std::env::current_exe().unwrap()).arg("--list").stdout(std::process::Stdio::null()).spawn().unwrap();
        let mut gone = me.clone();
        gone.pid = child.id();
        child.wait().unwrap();
        write(&gone);
        assert_eq!(lock_state(&path), LockState::Stale(gone));
        let mut other = me.clone();
        other.host = "another-computer".into();
        write(&other);
        assert_eq!(lock_state(&path), LockState::Elsewhere(other));
        std::fs::write(&path, "kt hunt, process 7, started then\n").unwrap();
        assert_eq!(lock_state(&path), LockState::Unknown("kt hunt, process 7, started then".into()));
        std::fs::remove_dir_all(&dir).ok();
    }
}
