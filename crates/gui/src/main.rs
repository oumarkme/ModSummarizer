// Copyright (C) 2026 Jen-Hsiang Ou
// SPDX-License-Identifier: GPL-3.0-or-later

// On Windows this is a GUI program: no console window opens.
#![cfg_attr(windows, windows_subsystem = "windows")]
//! ModSummarizer window. The page is the same `index.html` as in the browser mode; here its calls
//! reach Rust through one Tauri command, `api`, which hands them to `modsummarizer::Api`.
//! Closing the window ends the program.

use std::path::{Path, PathBuf};

use modsummarizer::Api;
use serde_json::{json, Value};
use tauri::{AppHandle, State};
use tauri_plugin_dialog::DialogExt;

fn text(v: &Value, k: &str) -> String {
    v.get(k)
        .and_then(Value::as_str)
        .unwrap_or("")
        .trim()
        .to_string()
}

/// A native file window. Blocks until the user answers, so it runs off the main thread.
fn pick(app: &AppHandle, v: &Value) -> (u16, Value) {
    let start = PathBuf::from(text(v, "start"));
    let mut d = app.dialog().file();
    let dir = if start.is_dir() {
        Some(start.clone())
    } else {
        start.parent().map(Path::to_path_buf)
    };
    if let Some(dir) = dir.filter(|d| d.is_dir()) {
        d = d.set_directory(dir);
    }
    let picked: Vec<PathBuf> = match text(v, "kind").as_str() {
        "alignments" => d
            .set_title("Choose CRAM or BAM files")
            .add_filter("CRAM or BAM", &["cram", "bam"])
            .blocking_pick_files()
            .unwrap_or_default()
            .into_iter()
            .filter_map(|p| p.into_path().ok())
            .collect(),
        "reference" => d
            .set_title("Choose the reference genome (FASTA)")
            .add_filter("FASTA", &["fa", "fasta", "fna", "gz"])
            .blocking_pick_file()
            .and_then(|p| p.into_path().ok())
            .into_iter()
            .collect(),
        _ => d
            .set_title("Choose the output folder")
            .blocking_pick_folder()
            .and_then(|p| p.into_path().ok())
            .into_iter()
            .collect(),
    };
    (
        200,
        json!({ "paths": picked.iter().map(|p| p.display().to_string()).collect::<Vec<_>>() }),
    )
}

#[tauri::command]
async fn api(
    app: AppHandle,
    state: State<'_, Api>,
    method: String,
    url: String,
    body: Value,
) -> Result<(u16, Value), String> {
    let api = state.inner().clone();
    tauri::async_runtime::spawn_blocking(move || {
        if method == "POST" && url == "/api/pick" {
            pick(&app, &body)
        } else {
            api.call(&method, &url, &body, true)
        }
    })
    .await
    .map_err(|e| e.to_string())
}

fn main() {
    tauri::Builder::default()
        .plugin(tauri_plugin_dialog::init())
        .manage(Api::new())
        .invoke_handler(tauri::generate_handler![api])
        .run(tauri::generate_context!())
        .expect("cannot start the ModSummarizer window");
}
