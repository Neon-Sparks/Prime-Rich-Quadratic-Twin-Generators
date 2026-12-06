"""T8: control panel. Plain asserts; run as a script:  python tests/test_panel.py
Starts panel/server.py on a spare port with a scratch results folder (never the project's results/)."""
import http.client
import json
import os
import socket
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def free_port():
    s = socket.socket()
    s.bind(("127.0.0.1", 0))
    p = s.getsockname()[1]
    s.close()
    return p


def call(port, method, path, body=None, headers=None):
    c = http.client.HTTPConnection("127.0.0.1", port, timeout=20)
    h = dict(headers or {})
    if body is not None:
        h.setdefault("Content-Type", "application/json")
    c.request(method, path, json.dumps(body) if body is not None else None, h)
    r = c.getresponse()
    data = r.read()
    c.close()
    return r.status, data


def main():
    with tempfile.TemporaryDirectory() as tmp:
        port = free_port()
        proc = subprocess.Popen([sys.executable, str(ROOT / "panel" / "server.py"), "--no-browser", "--port", str(port),
                                 "--results", tmp], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        try:
            for _ in range(50):
                try:
                    call(port, "GET", "/api/state")
                    break
                except OSError:
                    time.sleep(0.2)
            # test_state_ok
            code, data = call(port, "GET", "/api/state")
            assert code == 200, code
            st = json.loads(data)
            assert st["job"]["running"] is False and "table" in st and "actions" in st
            # test_bad_host
            code, _ = call(port, "GET", "/api/state", headers={"Host": "evil.example:%d" % port})
            assert code == 403, code
            # a POST without the panel header is refused
            code, _ = call(port, "POST", "/api/start", {"action": "plan", "params": {"d1": 1, "d2": 2}})
            assert code == 403, code
            # test_lock_refuses: RUNNING holds a live pid that is not the server's job (this test's own)
            Path(tmp, "RUNNING").write_text(str(os.getpid()))
            hdr = {"X-KT-Panel": "1"}
            code, data = call(port, "POST", "/api/start", {"action": "run", "params": {"d1": 1, "d2": 2, "minutes": 1}}, hdr)
            assert code == 409, (code, data)
            assert json.loads(data)["error"], data
            code, _ = call(port, "POST", "/api/start", {"action": "selftest", "params": {}}, hdr)
            assert code == 409, code
            assert json.loads(call(port, "GET", "/api/state")[1])["job"]["outside"] == os.getpid()
            # a dead pid does not block: bad numbers are a plain 400 (nothing is started)
            Path(tmp, "RUNNING").unlink()
            code, _ = call(port, "POST", "/api/start", {"action": "run", "params": {"d1": 5, "d2": 2, "minutes": 1}}, hdr)
            assert code == 400, code
            code, _ = call(port, "POST", "/api/start", {"action": "run", "params": {"d1": 1, "d2": 2, "minutes": 1, "tag": "a b; x"}}, hdr)
            assert code == 400, code
            # with --results every job start is refused (400), so a test server never touches the project
            code, data = call(port, "POST", "/api/start", {"action": "plan", "params": {"d1": 1, "d2": 2}}, hdr)
            assert code == 400 and "results" in json.loads(data)["error"], (code, data)
            # parameter checks and argument building, directly
            sys.path.insert(0, str(ROOT / "panel"))
            import server
            for bad in ({"tag": "-x"}, {"tag": "a b"}, {"tag": "é"}, {"tag": "x" * 25}):
                try:
                    server.check_params("factor", bad)
                    raise AssertionError(bad)
                except ValueError:
                    pass
            for v in ("1e400", "inf", "nan"):
                try:
                    server.check_params("run", {"d1": 1, "d2": 2, "minutes": 1, "score_to": v})
                    raise AssertionError(v)
                except ValueError:
                    pass
            ok = server.check_params("interval", {"tag": "run2"})
            assert server.ACTIONS["interval"][2](ok) == ["kt_verify.py", "interval", "--tag", "run2"]
            assert server.ACTIONS["exact"][2](server.check_params("exact", {})) == ["kt_verify.py", "finalists", "36"]
            # score_to 253 to 32767; refine_to below 10^8 only for a test tag
            base = {"d1": 1, "d2": 2, "minutes": 1}
            for bad in ({"score_to": 252}, {"score_to": 32768}, {"refine_to": 10 ** 7},
                        {"refine_to": 10 ** 7, "tag": "run2"}):
                try:
                    server.check_params("run", dict(base, **bad))
                    raise AssertionError(bad)
                except ValueError:
                    pass
            for good in ({"score_to": 253}, {"score_to": 32767}, {"refine_to": 10 ** 7, "tag": "test_x"}):
                server.check_params("run", dict(base, **good))
            # a negative or oversized Content-Length does not block the handler
            for cl in ("-1", "5000000"):
                c = http.client.HTTPConnection("127.0.0.1", port, timeout=10)
                c.putrequest("POST", "/api/pause")
                for k, v in (("Content-Type", "application/json"), ("X-KT-Panel", "1"), ("Content-Length", cl)):
                    c.putheader(k, v)
                c.endheaders()
                r = c.getresponse()
                r.read()
                c.close()
                assert r.status in (200, 400, 409, 413), (cl, r.status)   # answered, not blocked
            # pause with no search running is refused; the project's results folder is untouched
            code, _ = call(port, "POST", "/api/pause", {"on": True}, hdr)
            assert code == 409, code
            print("test_panel: all tests passed")
        finally:
            proc.terminate()
            proc.wait(timeout=10)


if __name__ == "__main__":
    main()
