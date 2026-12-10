//! The window's settings, kept in `settings.json` in its settings folder: the default results folder, device,
//! threads and low priority for new hunts, the look (light, dark or the system's) and the minutes after which the
//! page's server ends when no page asks. The file does not exist until the first save, which is how the window
//! knows a first run (the welcome screen).

use super::plan::FieldError;
use serde_json::{json, Value};
use std::path::{Path, PathBuf};

/// The largest idle time taken, in minutes (one week).
pub const MAX_IDLE: f64 = 7.0 * 24.0 * 60.0;

#[derive(Clone, Debug, PartialEq)]
pub struct Settings {
    /// The default results folder (absolute); None: the program's default.
    pub results: Option<String>,
    /// `auto`, `cpu` or `gpu:<card number>`.
    pub device: String,
    /// Processor threads; None: all.
    pub threads: Option<usize>,
    /// `system`, `light` or `dark`.
    pub theme: String,
    /// Minutes after the last request of a page before the server ends; 0: never.
    pub idle_minutes: f64,
    /// Start hunts at low priority.
    pub low_priority: bool,
}

impl Default for Settings {
    fn default() -> Self {
        Settings { results: None, device: "auto".into(), threads: None, theme: "system".into(), idle_minutes: 10.0, low_priority: true }
    }
}

impl Settings {
    pub fn to_json(&self) -> Value {
        json!({ "v": 1, "results": self.results, "device": self.device, "threads": self.threads, "theme": self.theme,
                "idle_minutes": self.idle_minutes, "low_priority": self.low_priority })
    }

    /// The settings of a JSON object, or the fields that are wrong. A field left out keeps its default.
    pub fn from_json(v: &Value) -> Result<Settings, Vec<FieldError>> {
        let d = Settings::default();
        let mut errors = Vec::new();
        let mut bad = |field: &'static str, message: &str| errors.push(FieldError { field, message: message.into() });
        let results = match &v["results"] {
            Value::Null => None,
            Value::String(s) if s.trim().is_empty() => None,
            Value::String(s) if Path::new(s.trim()).is_absolute() => Some(s.trim().to_string()),
            _ => {
                bad("results", "Give the whole path of a folder, for example C:\\Users\\you\\Documents\\kt-results.");
                None
            }
        };
        let device = match v["device"].as_str() {
            None => d.device.clone(),
            Some(s) if s == "auto" || s == "cpu" => s.to_string(),
            Some(s) if s.strip_prefix("gpu:").is_some_and(|n| !n.is_empty() && n.len() <= 3 && n.bytes().all(|b| b.is_ascii_digit())) => s.to_string(),
            Some(_) => {
                bad("device", "Pick a device from the list.");
                d.device.clone()
            }
        };
        let threads = match &v["threads"] {
            Value::Null => None,
            x => match x.as_u64() {
                Some(n) if (1..=4096).contains(&n) => Some(n as usize),
                _ => {
                    bad("threads", "Give a whole number of threads, 1 or more.");
                    None
                }
            },
        };
        let theme = match v["theme"].as_str() {
            None => d.theme.clone(),
            Some(t) if ["system", "light", "dark"].contains(&t) => t.to_string(),
            Some(_) => {
                bad("theme", "Pick light, dark or the system's setting.");
                d.theme.clone()
            }
        };
        let idle_minutes = match &v["idle_minutes"] {
            Value::Null => d.idle_minutes,
            x => match x.as_f64() {
                Some(m) if (0.0..=MAX_IDLE).contains(&m) => m,
                _ => {
                    bad("idle_minutes", "Give a number of minutes from 0 to 10,080 (one week); 0 means never.");
                    d.idle_minutes
                }
            },
        };
        let low_priority = match &v["low_priority"] {
            Value::Null => d.low_priority,
            Value::Bool(b) => *b,
            _ => {
                bad("low_priority", "Tick or untick the box.");
                d.low_priority
            }
        };
        if errors.is_empty() {
            Ok(Settings { results, device, threads, theme, idle_minutes, low_priority })
        } else {
            Err(errors)
        }
    }
}

/// The settings file in the window's settings folder.
pub fn file(dir: &Path) -> PathBuf {
    dir.join("settings.json")
}

/// The saved settings, or None when there is no settings file yet (a first run). A file that cannot be read or is
/// wrong gives the defaults (and is not a first run).
pub fn load(dir: &Path) -> Option<Settings> {
    let text = std::fs::read_to_string(file(dir)).ok()?;
    let v: Value = serde_json::from_str(&text).unwrap_or(Value::Null);
    Some(Settings::from_json(&v).unwrap_or_default())
}

/// Writes the settings (through a temporary file, so a crash leaves the old file or the new one).
pub fn save(dir: &Path, s: &Settings) -> Result<(), String> {
    std::fs::create_dir_all(dir).map_err(|e| format!("{}: {e}", dir.display()))?;
    let path = file(dir);
    let tmp = dir.join("settings.json.tmp");
    std::fs::write(&tmp, serde_json::to_string_pretty(&s.to_json()).unwrap_or_default()).map_err(|e| format!("{}: {e}", tmp.display()))?;
    std::fs::rename(&tmp, &path).map_err(|e| format!("{}: {e}", path.display()))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn settings_are_checked_saved_and_loaded() {
        let d = std::env::temp_dir().join(format!("kt_gui_settings_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        assert_eq!(load(&d), None, "no file: a first run");
        let abs = if cfg!(windows) { "C:\\kt-results" } else { "/home/x/kt-results" };
        let v = json!({ "results": abs, "device": "gpu:1", "threads": 6, "theme": "dark", "idle_minutes": 0, "low_priority": false });
        let s = Settings::from_json(&v).unwrap();
        assert_eq!((s.results.as_deref(), s.device.as_str(), s.threads, s.theme.as_str(), s.idle_minutes, s.low_priority), (Some(abs), "gpu:1", Some(6), "dark", 0.0, false));
        save(&d, &s).unwrap();
        assert_eq!(load(&d), Some(s));
        // Left-out fields keep their defaults.
        assert_eq!(Settings::from_json(&json!({})).unwrap(), Settings::default());
        // Wrong fields are named.
        let e = Settings::from_json(&json!({ "results": "relative/folder", "device": "phone", "threads": 0, "theme": "sepia",
                                             "idle_minutes": -1, "low_priority": "yes" })).unwrap_err();
        let fields: Vec<&str> = e.iter().map(|e| e.field).collect();
        assert_eq!(fields, ["results", "device", "threads", "theme", "idle_minutes", "low_priority"]);
        // A spoilt file gives the defaults.
        std::fs::write(file(&d), "{").unwrap();
        assert_eq!(load(&d), Some(Settings::default()));
        std::fs::remove_dir_all(&d).ok();
    }
}
