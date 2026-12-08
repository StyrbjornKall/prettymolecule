import http.client
import json
import threading
import urllib.error
import urllib.request

import pytest

from prettymolecule.app import clean_settings, make_server, render_request

from conftest import PHENOL_INCHI, SMILES

FAST = {"confs": 2}


# ---- request logic -----------------------------------------------------------
def test_render_request_returns_all_three_views():
    d = render_request({"structure": SMILES, "name": "bromacil", "settings": FAST})
    assert d["formula"] == "C9H13BrN2O2" and d["heavy_atoms"] == 14
    assert d["svg_2d"].startswith("<svg") and d["svg_3d"].startswith("<svg")
    assert d["svg_2d"] != d["svg_3d"]
    assert "V2000" in d["viewer"]["block"]


def test_render_request_accepts_inchi():
    d = render_request({"structure": PHENOL_INCHI, "settings": FAST})
    assert d["formula"] == "C6H6O"


def test_tilt_changes_3d_svg_but_not_viewer_payload():
    a = render_request({"structure": SMILES, "settings": {**FAST, "rx": 80}})
    b = render_request({"structure": SMILES, "settings": {**FAST, "rx": -80}})
    assert a["svg_3d"] != b["svg_3d"]
    assert a["viewer"] == b["viewer"]        # the browser keeps the user's view on tilt changes


def test_hydrogens_change_viewer_payload():
    a = render_request({"structure": SMILES, "settings": {**FAST, "hydrogens": "none"}})
    b = render_request({"structure": SMILES, "settings": {**FAST, "hydrogens": "all"}})
    assert a["viewer"] != b["viewer"]


@pytest.mark.parametrize("payload,fragment", [
    ({"structure": ""}, "Enter a SMILES"),
    ({"structure": "((("}, "Could not parse"),
    ({"structure": "C" * 2500}, "too long"),
    ({"structure": "C" * 200}, "too large"),
    ({"structure": "C", "settings": {"hydrogens": "lots"}}, "must be one of"),
    ({"structure": "C", "settings": {"ball_size": "abc"}}, "not a number"),
    ({"structure": "C", "settings": {"rx": float("nan")}}, "finite"),
    ({"structure": "C", "settings": {"background": 'red" onload="x'}}, "colour"),
    ({"structure": "C", "settings": "nope"}, "Bad request"),
    ("nope", "Bad request"),
])
def test_bad_requests_raise_value_error(payload, fragment):
    with pytest.raises(ValueError, match=fragment):
        render_request(payload)


def test_clean_settings_clamps_and_normalises():
    s = clean_settings({"ball_size": 99, "confs": 10_000, "width": -5, "rx": 9999, "seed": "12.0"})
    assert (s["ball_size"], s["confs"], s["width"], s["rx"], s["seed"]) == (2.5, 50, 200, 360, 12)
    assert clean_settings({})["background"] is None
    assert clean_settings({"background": " #FFF "})["background"] == "#FFF"


# ---- HTTP server -------------------------------------------------------------
@pytest.fixture(scope="module")
def server():
    httpd = make_server({"background": "white", "hydrogens": "all"})
    threading.Thread(target=httpd.serve_forever, daemon=True).start()
    yield httpd
    httpd.shutdown()
    httpd.server_close()


def post(server, payload, headers=None, raw=None):
    url = f"http://127.0.0.1:{server.server_address[1]}/api/render"
    h = {"Content-Type": "application/json", **(headers or {})}
    data = raw if raw is not None else json.dumps(payload).encode()
    try:
        with urllib.request.urlopen(urllib.request.Request(url, data=data, headers=h, method="POST")) as r:
            return r.status, json.loads(r.read())
    except urllib.error.HTTPError as e:
        return e.code, json.loads(e.read())


def raw_request(server, method, path, headers=None, body=None):
    conn = http.client.HTTPConnection("127.0.0.1", server.server_address[1])
    conn.request(method, path, body, headers or {})
    return conn.getresponse().status


def test_page_is_served_with_cli_defaults(server):
    with urllib.request.urlopen(f"http://127.0.0.1:{server.server_address[1]}/") as r:
        page = r.read().decode()
        assert r.status == 200 and r.headers["Cache-Control"] == "no-store"
    assert '"background": "white"' in page and '"hydrogens": "all"' in page
    assert "__BOOT__" not in page and "__VIEWER_SRC__" not in page


def test_api_render_ok(server):
    code, d = post(server, {"structure": "CCO", "settings": FAST})
    assert code == 200 and d["formula"] == "C2H6O"


def test_api_errors(server):
    assert post(server, {"structure": ""})[0] == 422
    assert post(server, {"structure": "((("})[0] == 422
    assert post(server, None, raw=b"{not json")[0] == 400
    assert post(server, {}, headers={"Content-Type": "text/plain"})[0] == 415
    assert post(server, {"structure": "C"}, raw=b'{"structure":"C","settings":{"rx":NaN}}')[0] == 422


def test_unknown_paths_and_oversized_bodies(server):
    assert raw_request(server, "GET", "/nope") == 404
    assert raw_request(server, "POST", "/api/render",
                       {"Content-Type": "application/json", "Content-Length": "999999"}, b"{}") == 413


def test_foreign_host_header_is_refused(server):           # DNS rebinding
    assert raw_request(server, "GET", "/", {"Host": "evil.example"}) == 403


def test_foreign_origin_is_refused(server):                # cross-site request
    port = server.server_address[1]
    status = raw_request(server, "POST", "/api/render",
                         {"Host": f"127.0.0.1:{port}", "Origin": "http://evil.example",
                          "Content-Type": "application/json"}, b'{"structure":"C"}')
    assert status == 403
