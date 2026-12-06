"""Control panel for the kn^2 +- 1 twin search: a small local web server and one page.

  python panel/server.py                  start it and open the page in the browser
  python panel/server.py --no-browser     start it without opening the browser
  python panel/server.py --results DIR    read and write DIR instead of the project's results folder (tests)
  python panel/server.py --port N         use exactly port N (default: the first free one from 8800 to 8809)

Listens on 127.0.0.1 only. Standard library only. Runs one job at a time as its own process, from a fixed list of
actions with checked numbers (never a shell command from the page). Every job's output goes to
logs/panel_YYYYMMDD_HHMMSS_<action>.log. The control files are the search's own: results/STOP, results/PAUSE and the
lock results/RUNNING (holds the process id of the program using the card and the results).
"""
import datetime
import json
import os
import re
import subprocess
import sys
import threading
import time
import webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
SOFT = os.path.join(ROOT, "software")
LOGS = os.path.join(ROOT, "logs")
PAGE = os.path.join(HERE, "index.html")
PORTS = range(8800, 8810)
MAX_BODY = 1_000_000
HEADER = "X-KT-Panel"
FIGURES = ("kt_best_c2.png", "kt_singles.png", "kt_runs.png", "kt_count.png")
LOW = getattr(subprocess, "BELOW_NORMAL_PRIORITY_CLASS", 0) | getattr(subprocess, "CREATE_NO_WINDOW", 0)
QUIET = getattr(subprocess, "CREATE_NO_WINDOW", 0)

RESULTS = os.path.join(ROOT, "results")
DEFAULT_RESULTS = RESULTS
FIGDIR = os.path.join(ROOT, "report", "figures")


def set_results(path):
    """Point every results file at `path` (tests use a scratch folder; its figures go to path/figures)."""
    global RESULTS, FIGDIR
    RESULTS = os.path.abspath(path)
    FIGDIR = os.path.join(RESULTS, "figures")


def p_stop():
    return os.path.join(RESULTS, "STOP")


def p_pause():
    return os.path.join(RESULTS, "PAUSE")


def p_lock():
    return os.path.join(RESULTS, "RUNNING")


def p_data():
    return os.path.join(RESULTS, "kt_digits.json")


def _score_args(p, args):
    if p.get("score_to") not in (None, ""):
        args += ["--score-to", str(p["score_to"])]
    if p.get("refine_to") not in (None, ""):
        args += ["--refine-to", str(p["refine_to"])]
    if p.get("cpu"):
        args += ["--cpu"]
    return args


def _tagarg(p):
    return ["--tag", p["tag"]] if p.get("tag") else []


def _run_args(p):
    args = ["kt_digits.py", "run", str(p["d1"]), str(p["d2"]), str(p["minutes"])]
    if p.get("seed") not in (None, ""):
        args += ["--seed", str(p["seed"])]
    if p.get("tag"):
        args += ["--tag", p["tag"]]
    return _score_args(p, args)


def _plan_args(p):
    return ["kt_digits.py", "plan", str(p["d1"]), str(p["d2"])] + ([str(p["minutes"])] if p.get("minutes") else [])


# action -> (needs the card or the results lock, description, function building the argument list)
ACTIONS = {
    "run": (True, "search sizes D1 to D2", _run_args),
    "plan": (False, "show the plan for sizes D1 to D2", _plan_args),
    "selftest": (True, "card self-test", lambda p: ["kt_gpu.py", "selftest"]),
    "cpu_checks": (False, "processor tests", lambda p: [os.path.join("..", "tests", "test_cpu.py")]),
    "check_small": (False, "check sizes 1 to 7 on the processor", lambda p: ["check_small.py", "7"]),
    "count": (True, "count twin values of every best k (n < 100,000)", lambda p: ["kt_digits.py", "count"]),
    "exact": (False, "exact C2 from class numbers (up to 36 digits)", lambda p: ["kt_verify.py", "finalists", "36"] + _tagarg(p)),
    "interval": (True, "proven range of C2 for every best k", lambda p: ["kt_verify.py", "interval"] + _tagarg(p)),
    "factor": (False, "factorise every best k and check it is squarefree", lambda p: ["kt_verify.py", "factor"] + _tagarg(p)),
    "record": (False, "rebuild the table and the graphs", None),      # two programs in a row, see start()
}


def alive(pid):
    """Is process `pid` running? (Windows: OpenProcess + exit code; elsewhere: kill 0.)"""
    if os.name == "nt":
        import ctypes
        k = ctypes.windll.kernel32
        h = k.OpenProcess(0x1000, False, int(pid))      # PROCESS_QUERY_LIMITED_INFORMATION
        if not h:
            return False
        code = ctypes.c_ulong()
        k.GetExitCodeProcess(h, ctypes.byref(code))
        k.CloseHandle(h)
        return code.value == 259                        # STILL_ACTIVE
    try:
        os.kill(int(pid), 0)
        return True
    except OSError:
        return False


lock = threading.Lock()
job = {"proc": None, "action": None, "log": None, "started": None, "args": None}
history = []


def job_running():
    p = job["proc"]
    return p is not None and p.poll() is None


def outside_search():
    """Process id of a program that is not the panel's own job and still holds RUNNING, else None."""
    try:
        with open(p_lock()) as f:
            pid = int(f.read().strip())
    except (OSError, ValueError):
        return None
    mine = job["proc"].pid if job_running() else None
    return pid if pid != mine and alive(pid) else None


def _int(p, name, lo, hi):
    try:
        v = int(str(p.get(name)).strip())
    except ValueError:
        raise ValueError(f"{name} must be a whole number")
    if not lo <= v <= hi:
        raise ValueError(f"{name} must be between {lo} and {hi}")
    return v


def check_params(action, p):
    out = {}
    if action in ("run", "plan"):
        d1, d2 = _int(p, "d1", 1, 75), _int(p, "d2", 1, 75)
        if d1 > d2:
            raise ValueError("sizes must satisfy 1 <= from <= to <= 75")
        out.update(d1=d1, d2=d2)
    if action in ("exact", "interval", "factor"):
        out.update(_tag(p))
    if action == "plan" and str(p.get("minutes", "")).strip():
        out["minutes"] = _minutes(p)
    if action == "run":
        out["minutes"] = _minutes(p)
        s = str(p.get("seed", "")).strip()
        if s:
            out["seed"] = _int(p, "seed", 0, 10 ** 9)
        out.update(_tag(p))
        for name, lo, hi in (("score_to", 253, 32767), ("refine_to", 10 ** 4, 10 ** 9)):
            if str(p.get(name, "")).strip():
                try:
                    v = int(float(str(p[name]).strip()))
                except (ValueError, OverflowError):
                    raise ValueError(f"{name} must be a number")
                if not lo <= v <= hi:
                    raise ValueError(f"{name} must be between {lo} and {hi}")
                out[name] = v
        if out.get("refine_to", 10 ** 8) < 10 ** 8 and not out.get("tag", "run1").startswith("test"):
            raise ValueError("refine_to below 10^8 is only for a tag starting with 'test' "
                             "(the record and figures read the 10^8 values)")
        out["cpu"] = bool(p.get("cpu"))
        if out["cpu"] and out["d2"] > 8:
            raise ValueError("processor only (CPU) is for 1 to 8 digits")
    return out


def _tag(p):
    tag = str(p.get("tag", "")).strip()
    if not tag:
        return {}
    if not re.fullmatch(r"[A-Za-z0-9_-]{1,24}", tag, re.ASCII) or tag.startswith("-"):
        raise ValueError("tag: letters, digits, _ and - only (24 at most, not starting with -)")
    return {"tag": tag}


def _minutes(p):
    try:
        m = float(str(p.get("minutes")).strip())
    except ValueError:
        raise ValueError("minutes must be a number")
    if not 0.1 <= m <= 600:
        raise ValueError("minutes must be between 0.1 and 600")
    return m


class Failed(RuntimeError):
    """The server could not start the job (HTTP 500)."""


class Refused(RuntimeError):
    """The request is valid but conflicts with what is running (HTTP 409)."""


def _record_chain():
    """The record and the figures, one after the other, as one job (a python -c driver, nothing from the page)."""
    code = ("import subprocess,sys\n"
            f"r={RESULTS!r};f={FIGDIR!r}\n"
            "for s in ('kt_record.py','kt_figures.py'):\n"
            "    print('==',s,flush=True)\n"
            "    c=subprocess.call([sys.executable,'-u',s,'--results',r,'--figures',f])\n"
            "    if c: sys.exit(c)\n")
    return ["-c", code]


def start(action, p):
    with lock:
        if action not in ACTIONS:
            raise ValueError("unknown action")
        if job_running():
            raise Refused(f"a job is already running ({job['action']}); stop it first")
        if ACTIONS[action][0]:
            pid = outside_search()
            if pid:
                raise Refused(f"a program (process {pid}) holds the card and the results; wait for it to finish "
                              f"or stop it")
        if os.path.abspath(RESULTS) != os.path.abspath(DEFAULT_RESULTS):
            raise ValueError("this panel was started with --results: jobs are not run (they would use the "
                             "project's results folder)")
        if action == "record" and redraw["busy"]:
            raise Refused("the table and graphs are being redrawn in the background; try again in a moment")
        params = check_params(action, p)
        args = _record_chain() if action == "record" else ACTIONS[action][2](params)
        for f in (p_stop(), p_pause()):
            if action == "run" and os.path.exists(f):
                os.remove(f)
        os.makedirs(LOGS, exist_ok=True)
        stamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
        log = os.path.join(LOGS, f"panel_{stamp}_{action}.log")
        fh = open(log, "w", encoding="utf-8")
        env = dict(os.environ, PYTHONIOENCODING="utf-8", PYTHONUNBUFFERED="1")
        try:
            proc = subprocess.Popen([sys.executable, "-u"] + args, cwd=SOFT, stdout=fh, stderr=subprocess.STDOUT,
                                    env=env, creationflags=QUIET)
        except OSError as e:
            fh.close()
            raise Failed(f"could not start the job: {e}")
        job.update(proc=proc, action=action, log=log, started=time.time(), args=args, fh=fh)
        history.insert(0, {"action": action, "args": " ".join(a for a in args if a != "-c")[:200], "log": os.path.basename(log),
                           "started": stamp, "status": "running"})
        return {"ok": True, "log": os.path.basename(log)}


def stop(force=False):
    with lock:
        if job_running() and force:
            pid = job["proc"].pid
            if os.name == "nt":                             # the whole tree: the search has worker processes
                subprocess.run(["taskkill", "/T", "/F", "/PID", str(pid)], capture_output=True, creationflags=QUIET)
            else:
                job["proc"].terminate()
            return {"ok": True, "note": "stopped at once"}
        if not job_running() and not outside_search():
            return {"ok": True, "note": "nothing running"}
        open(p_stop(), "w").close()
        if os.path.exists(p_pause()):
            os.remove(p_pause())                          # a paused search must wake up to see the stop
        return {"ok": True, "note": "stop requested: the search saves and stops after the progression in hand"}


def pause(on):
    with lock:
        if on:
            if not (job_running() and job["action"] == "run") and not outside_search():
                raise Refused("no search is running")
            open(p_pause(), "w").close()
            return {"ok": True, "note": "pause requested: the search waits after the progression in hand"}
        if os.path.exists(p_pause()):
            os.remove(p_pause())
        return {"ok": True, "note": "resumed"}


redraw = {"data_time": None, "busy": False, "last": None}


def auto_redraw():
    """Record and graphs in the background (low priority) whenever kt_digits.json changes (a size has finished)."""
    try:
        t = os.path.getmtime(p_data())
    except OSError:
        return
    with lock:
        if redraw["busy"] or t == redraw["data_time"] or (job_running() and job["action"] == "record"):
            return
        redraw.update(busy=True, data_time=t)
    results, figdir = RESULTS, FIGDIR

    def work():
        try:
            time.sleep(2)                                 # let the search finish writing the file
            env = dict(os.environ, PYTHONIOENCODING="utf-8")
            code = 0
            for s in ("kt_record.py", "kt_figures.py"):
                r = subprocess.run([sys.executable, s, "--results", results, "--figures", figdir], cwd=SOFT, env=env,
                                   capture_output=True, timeout=300, creationflags=LOW)
                code = code or r.returncode
            redraw["last"] = {"exit_code": code, "time": datetime.datetime.now().isoformat(timespec="seconds")}
        except Exception as e:
            redraw["last"] = {"exit_code": None, "error": str(e)[:200],
                              "time": datetime.datetime.now().isoformat(timespec="seconds")}
        finally:
            redraw["busy"] = False
    threading.Thread(target=work, daemon=True).start()


def newest_log():
    try:
        logs = [os.path.join(LOGS, f) for f in os.listdir(LOGS) if f.endswith(".log")]
        return max(logs, key=os.path.getmtime) if logs else None
    except OSError:
        return None


def tail(path, n=60):
    try:
        with open(path, encoding="utf-8", errors="replace") as f:
            lines = [ln.rstrip() for ln in f if "CUDA path" not in ln and "warnings.warn" not in ln]
        return lines[-n:]
    except OSError:
        return []


def gpu_status():
    try:
        out = subprocess.run(["nvidia-smi", "--query-gpu=name,utilization.gpu,temperature.gpu,memory.used,memory.total",
                              "--format=csv,noheader,nounits"], capture_output=True, text=True, timeout=5,
                             creationflags=QUIET).stdout.strip().splitlines()[0]
        name, util, temp, used, total = [x.strip() for x in out.split(",")]
        return {"name": name, "util": int(util), "temp": round(float(temp)), "mem_used": int(used), "mem_total": int(total)}
    except Exception:
        return None


def _json(path, default):
    try:
        with open(path, encoding="utf-8") as f:
            return json.load(f)
    except (OSError, ValueError):
        return default


def table():
    """{"runs": [tag...], "sizes": {D: {tag: {k, C2, method, seconds}}}} for the non-test runs, side by side."""
    raw = _json(p_data(), {})
    runs, sizes = [], {}
    for tag, store in raw.get("runs", {}).items():
        if tag.startswith("test"):
            continue
        runs.append(tag)
        for D, r in store.items():
            if not r.get("best"):
                continue
            b = r["best"][0]
            key = next((x for x in ("C2_1e8", "C2_1e7", "C2_1e6") if x in b), None)
            sizes.setdefault(D, {})[tag] = {"k": str(b["k"]), "C2": b.get(key), "method": r.get("method"),
                                            "seconds": r.get("seconds")}
    return {"runs": runs, "sizes": sizes}


def state():
    with lock:
        running = job_running()
        p = job["proc"]
        if p is not None and not running and history and history[0]["status"] == "running":
            history[0]["status"] = "finished" if p.returncode == 0 else f"ended (code {p.returncode})"
            try:
                job["fh"].close()
            except Exception:
                pass
        outside = outside_search()
        cur = {"action": job["action"], "running": running,
               "log": os.path.basename(job["log"]) if job["log"] else None,
               "seconds": round(time.time() - job["started"]) if job["started"] else None,
               "stop_requested": os.path.exists(p_stop()), "paused": os.path.exists(p_pause()),
               "outside": outside}
        lines = tail(job["log"]) if job["log"] else []
    if outside and not running:                           # a search started from the command line: its newest log
        lg = newest_log()
        cur.update(action="search started outside the panel", log=os.path.basename(lg) if lg else None, seconds=None)
        lines = tail(lg) if lg else []
    auto_redraw()
    prog = _json(os.path.join(RESULTS, "progress.json"), {})
    rec = _json(os.path.join(RESULTS, "kt_record.json"), {}).get("sizes", {})
    best = {D: {k: v.get(k) for k in ("k", "C2_1e8", "run", "method", "verification", "factor_text")}
            for D, v in rec.items()}
    figs = {f: os.path.getmtime(os.path.join(FIGDIR, f)) for f in FIGURES if os.path.exists(os.path.join(FIGDIR, f))}
    return {"job": cur, "log": lines, "history": history[:15], "progress": prog, "best": best, "table": table(),
            "gpu": gpu_status(), "figures": figs, "redrawing": redraw["busy"], "last_redraw": redraw["last"],
            "actions": {k: {"card": v[0], "what": v[1]} for k, v in ACTIONS.items()}}


class Handler(BaseHTTPRequestHandler):
    server_version = "KTPanel/1"

    def log_message(self, *a):
        pass

    def _host_ok(self):
        host = self.headers.get("Host", "")
        return host in (f"127.0.0.1:{self.server.server_port}", f"localhost:{self.server.server_port}")

    def _send(self, code, body, ctype="application/json"):
        data = body if isinstance(body, bytes) else json.dumps(body).encode("utf-8")
        self.send_response(code)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(data)))
        self.send_header("Cache-Control", "no-store")
        self.send_header("X-Content-Type-Options", "nosniff")
        self.end_headers()
        self.wfile.write(data)

    def do_GET(self):
        if not self._host_ok():
            return self._send(403, {"error": "bad host"})
        path = self.path.split("?")[0]
        if path == "/":
            with open(PAGE, "rb") as f:
                return self._send(200, f.read(), "text/html; charset=utf-8")
        if path == "/api/state":
            return self._send(200, state())
        if path.startswith("/fig/") and path[5:] in FIGURES:
            fp = os.path.join(FIGDIR, path[5:])
            if os.path.exists(fp):
                with open(fp, "rb") as f:
                    return self._send(200, f.read(), "image/png")
        self._send(404, {"error": "not found"})

    def do_POST(self):
        # only the page itself can post: right host, JSON body and the panel's own header (a cross-site form cannot set it)
        if not self._host_ok() or self.headers.get(HEADER) != "1" or \
                not self.headers.get("Content-Type", "").startswith("application/json"):
            return self._send(403, {"error": "refused"})
        try:
            n = int(self.headers.get("Content-Length", 0))
            if n > MAX_BODY:
                return self._send(413, {"error": "request too large"})
            n = max(n, 0)
            body = json.loads(self.rfile.read(n) or b"{}")
            if self.path == "/api/start":
                return self._send(200, start(str(body.get("action")), body.get("params", {})))
            if self.path == "/api/stop":
                return self._send(200, stop(bool(body.get("force"))))
            if self.path == "/api/pause":
                return self._send(200, pause(bool(body.get("on"))))
            return self._send(404, {"error": "not found"})
        except Refused as e:
            return self._send(409, {"error": str(e)})
        except Failed as e:
            return self._send(500, {"error": str(e)})
        except (ValueError, OverflowError, RuntimeError, AttributeError) as e:
            return self._send(400, {"error": str(e)})


def main():
    a = sys.argv[1:]
    ports = PORTS
    if "--results" in a:
        set_results(a[a.index("--results") + 1])
    if "--port" in a:
        ports = [int(a[a.index("--port") + 1])]
    for port in ports:
        try:
            srv = ThreadingHTTPServer(("127.0.0.1", port), Handler)
            break
        except OSError:
            continue
    else:
        sys.exit("no free port between 8800 and 8809")
    url = f"http://127.0.0.1:{port}/"
    print(f"Twin generator control panel: {url}  (Ctrl+C to quit)", flush=True)
    if "--no-browser" not in a:
        threading.Timer(0.8, lambda: webbrowser.open(url)).start()
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass


if __name__ == "__main__":
    main()
