// Copyright (C) 2026 Jen-Hsiang Ou
// SPDX-License-Identifier: GPL-3.0-or-later

//! ModSummarizer command line, and the browser mode: a local server (127.0.0.1 only) with a
//! one-page UI that exits when the page is closed. Windows and macOS users get the Tauri program
//! (`crates/gui`); this program is the Linux build and the command line everywhere.

use std::io::{Cursor, Read as _};
use std::sync::Arc;
use std::time::Duration;

use modsummarizer::{Api, INDEX, VERSION};
use serde_json::{json, Value};
use tiny_http::{Header, Method, Request, Response, Server};

mod cli;

/// Requests that change anything must carry this header; a page from another site cannot add
/// it without a CORS preflight, which this server never answers.
const GUARD: &str = "X-ModSummarizer";

type Resp = Response<Cursor<Vec<u8>>>;

fn json_resp(code: u16, v: Value) -> Resp {
    Response::from_string(v.to_string())
        .with_status_code(code)
        .with_header(Header::from_bytes("Content-Type", "application/json").unwrap())
}

/// `127.0.0.1` or `localhost`, with or without a port, and nothing longer.
fn is_local_host(host: &str) -> bool {
    let name = match host.rsplit_once(':') {
        Some((name, port)) if port.parse::<u16>().is_ok() => name,
        _ => host,
    };
    name == "127.0.0.1" || name.eq_ignore_ascii_case("localhost")
}

fn handle(api: &Api, mut req: Request) {
    let full = req.url().to_string();
    let (url, _) = full.split_once('?').unwrap_or((full.as_str(), ""));
    let method = req.method().clone();
    let guarded = req
        .headers()
        .iter()
        .any(|h| h.field.as_str().as_str().eq_ignore_ascii_case(GUARD));
    let mut body = String::new();
    if method == Method::Post {
        let _ = req.as_reader().take(1 << 20).read_to_string(&mut body);
    }
    let v: Value = serde_json::from_str(&body).unwrap_or(Value::Null);
    // Only this computer's own address: stops another site that points its name at 127.0.0.1.
    let local = req
        .headers()
        .iter()
        .any(|h| h.field.equiv("Host") && is_local_host(h.value.as_str()));
    if !local {
        let _ = req.respond(json_resp(403, json!({ "error": "Forbidden." })));
        return;
    }
    // Ping and bye change nothing and come from sendBeacon, which cannot add headers.
    let open_post = url == "/api/ping" || url == "/api/bye";
    if method == Method::Post && !guarded && !open_post {
        let _ = req.respond(json_resp(403, json!({ "error": "Forbidden." })));
        return;
    }
    let resp = match (method.as_str(), url) {
        ("GET", "/") => Response::from_string(INDEX)
            .with_header(Header::from_bytes("Content-Type", "text/html; charset=utf-8").unwrap())
            .with_header(Header::from_bytes("Cache-Control", "no-store").unwrap()),
        ("POST", "/api/ping") => {
            api.ping();
            json_resp(200, json!({ "ok": true }))
        }
        ("POST", "/api/bye") => {
            api.bye();
            json_resp(200, json!({ "ok": true }))
        }
        ("POST", "/api/pick") => json_resp(
            501,
            json!({ "error": "File windows are not available here; type or paste the path." }),
        ),
        (m, _) => {
            let (code, v) = api.call(m, &full, &v, false);
            json_resp(code, v)
        }
    };
    let _ = req.respond(resp);
}

/// tiny_http 0.12 can leave a new connection waiting while another stays open; a connection
/// made twice a second makes a free thread take what is waiting.
fn keep_serving(mut own: std::net::SocketAddr) {
    if own.ip().is_unspecified() {
        own.set_ip(std::net::Ipv4Addr::LOCALHOST.into());
    }
    loop {
        std::thread::sleep(Duration::from_millis(500));
        let _ = std::net::TcpStream::connect_timeout(&own, Duration::from_secs(1));
    }
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.first().is_some_and(|a| a == "run") {
        std::process::exit(cli::main(&args));
    }
    if args.iter().any(|a| a == "-h" || a == "--help") {
        println!(
            "ModSummarizer {VERSION}\n\nNo arguments: open the page in your browser.\n  --no-browser  do not open a browser\n  --port N      use this port\n\nCommand line, no browser:\n  ModSummarizer run --help"
        );
        return;
    }
    if args.iter().any(|a| a == "--version") {
        println!("ModSummarizer {VERSION}");
        return;
    }
    let no_browser = args.iter().any(|a| a == "--no-browser");
    let port: u16 = args
        .iter()
        .position(|a| a == "--port")
        .and_then(|i| args.get(i + 1))
        .and_then(|p| p.parse().ok())
        .unwrap_or(0);
    let api = Api::new();
    let server = Arc::new(
        Server::http(format!("127.0.0.1:{port}")).unwrap_or_else(|e| {
            eprintln!("Cannot start the local server: {e}");
            std::process::exit(1);
        }),
    );
    let addr = server.server_addr().to_ip();
    let url = addr.map(|a| format!("http://{a}/")).unwrap_or_default();
    println!("ModSummarizer {VERSION} is running at {url}\nClose the browser tab to quit.");
    for _ in 0..4 {
        let (srv, api) = (Arc::clone(&server), api.clone());
        std::thread::spawn(move || {
            while let Ok(req) = srv.recv() {
                let api = api.clone();
                std::thread::spawn(move || handle(&api, req));
            }
        });
    }
    if let Some(own) = addr {
        std::thread::spawn(move || keep_serving(own));
    }
    if !no_browser && open::that(&url).is_err() {
        println!("Open this address in a web browser: {url}");
    }
    api.wait_for_page_to_leave();
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn only_local_hosts() {
        for ok in ["127.0.0.1:8793", "localhost:1", "localhost", "127.0.0.1"] {
            assert!(is_local_host(ok), "{ok}");
        }
        for bad in [
            "localhost.evil.example:80",
            "127.0.0.1.evil.example",
            "evil.example",
        ] {
            assert!(!is_local_host(bad), "{bad}");
        }
    }
}
