#!/usr/bin/env python3
"""Local screenshots of the deck slides, for checking layout before publishing.

    python preview.py [slide ids]

Swaps the /_blob/<id> references for the local fig/*.png, renders each slide at
1920 x 1080 with headless Chrome into preview/<id>.png and tiles them four to a
contact sheet (preview/_sheet<n>.png). Needs make_assets.py and make_slides.py first.
The slide format's own shapes (x-shape) are drawn as plain blocks here.
"""
import json, os, re, subprocess, sys
ROOT =os.path.dirname(os.path.abspath(__file__))
blob = json.load(open(f"{ROOT}/blobmap.json"))
order = json.load(open(f"{ROOT}/project/deck.json"))["order"]
want = sys.argv[1:] or order
os.makedirs(f"{ROOT}/preview", exist_ok=True)
base = """* { margin: 0 } body { font: 32px/1.2 sans-serif }
body > section { width: 1920px !important; height: 1080px !important; overflow: hidden !important; box-sizing: border-box !important; position: relative; isolation: isolate }
aside { display: none !important }
h1 { font-size: 96px; font-weight: 600 } h2 { font-size: 64px; font-weight: 600 } h3 { font-size: 44px; font-weight: 600 }
p, li, h1, h2, h3, td, th { overflow-wrap: break-word; text-wrap: pretty }
table { width: 100%; border-collapse: separate; border-spacing: 0; border: solid #0003; border-width: 2px 0 0 2px }
th, td { padding: .35em .6em; text-align: left; border: solid #0003; border-width: 0 2px 2px 0 }
x-shape, x-icon, x-embed { display: block }"""
css = open(f"{ROOT}/project/deck.css").read()
chrome = "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"
for sid in want:
    html = open(f"{ROOT}/project/slides/{sid}.html").read()
    html = re.sub(r"/_blob/([0-9a-f]+)", lambda m: f"../fig/{blob[m.group(1)]}.png", html)
    page = f"""<!DOCTYPE html><html><head><meta charset="utf-8"><link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=Space+Grotesk:wght@300..700&family=Inter:wght@400;600&display=swap"><style>{base}\n{css}\nsection {{ counter-reset: page {order.index(sid)}; }}</style></head><body>{html}</body></html>"""
    open(f"{ROOT}/preview/{sid}.html", "w").write(page)
    subprocess.run([chrome, "--headless=new", "--disable-gpu", "--hide-scrollbars", "--window-size=1920,1080", "--virtual-time-budget=4000",
                    f"--screenshot={ROOT}/preview/{sid}.png", f"file://{ROOT}/preview/{sid}.html"], capture_output=True)
from PIL import Image
for k in range(0, len(want), 4):
    ims = [Image.open(f"{ROOT}/preview/{s}.png").resize((960, 540)) for s in want[k:k + 4]]
    sheet = Image.new("RGB", (1930, 1090), "#888")
    for n, im in enumerate(ims):
        sheet.paste(im, (n % 2 * 970, n // 2 * 550))
    sheet.save(f"{ROOT}/preview/_sheet{k // 4}.png")
