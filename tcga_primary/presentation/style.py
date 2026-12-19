"""Shared deck style for generated slides."""
BG      = "#FAF7F2"
NAVY    = "#16335E"
INK     = "#2B3A4A"
ORANGE  = "#E8795C"
TEAL    = "#3A9B97"
AMBER   = "#DEA74C"
GREY    = "#A3A29E"
GREYLN  = "#C9C6C0"
MUTE    = "#8C8B86"

HEAD = """<!DOCTYPE html><html><head><meta charset="utf-8"><style>
* {{ box-sizing:border-box; }}
body {{ margin:0; width:1920px; height:1080px; background:{BG};
  font-family:'Inter','Lato',sans-serif; color:{INK};
  -webkit-font-smoothing:antialiased; position:relative; overflow:hidden; }}
.blob {{ position:absolute; border-radius:50%; }}
h1 {{ font-family:'Montserrat','Inter',sans-serif; font-weight:800;
  font-size:{H1}px; color:{NAVY}; margin:0; letter-spacing:-.025em; line-height:1.06; }}
</style></head><body>
<div class="blob" style="width:520px;height:420px;right:-90px;top:-130px;background:{ORANGE};opacity:.06;"></div>
<div class="blob" style="width:330px;height:300px;right:150px;top:120px;background:{TEAL};opacity:.05;"></div>
<div class="blob" style="width:560px;height:480px;right:-150px;bottom:-190px;background:#8FA8C4;opacity:.16;"></div>
<div class="blob" style="width:240px;height:220px;right:230px;bottom:-60px;background:{ORANGE};opacity:.07;"></div>
"""

def head(h1=60):
    return HEAD.format(BG=BG, NAVY=NAVY, ORANGE=ORANGE, TEAL=TEAL, INK=INK, H1=h1)

def pill(c, txt, filled=True, fs=20):
    style = (f"background:{c};" if filled else f"background:{BG};border:2.5px solid {c};")
    return (f'<span style="display:inline-flex;align-items:center;margin-right:34px;">'
            f'<span style="width:46px;height:12px;border-radius:6px;{style}'
            f'display:inline-block;margin-right:12px;"></span>'
            f'<span style="font-size:{fs}px;color:{INK};">{txt}</span></span>')
