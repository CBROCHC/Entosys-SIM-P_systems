"""viewer.py - Empaqueta la grabación en un único archivo HTML offline con D3.js."""
from __future__ import annotations

import json
from pathlib import Path

ASSETS = Path(__file__).parent / "assets"


def build_html(recording: dict) -> str:
    """Devuelve un HTML completo 100 % autocontenido (CSS + D3 v7 + JS + datos)."""
    data = json.dumps(recording, ensure_ascii=False, separators=(",", ":")).replace("</", "<\\/")
    tpl = (ASSETS / "viewer.html").read_text(encoding="utf-8")
    return (
        tpl
        .replace("/*__CSS__*/", (ASSETS / "viewer.css").read_text(encoding="utf-8"))
        .replace("/*__D3__*/", (ASSETS / "d3.min.js").read_text(encoding="utf-8"))
        .replace("/*__JS__*/", (ASSETS / "viewer.js").read_text(encoding="utf-8"))
        .replace("/*__DATA__*/null", data)
    )
