# Thumbnails of the documentation cards of the home page (160x120 png)
# Usage (from doc/sphinx): python3 make_home_cards.py
import os
from PIL import Image
W, H = 160, 120
# card: (source, crop box in fractions (x0, y0, x1, y1) or None = centered square)
cards = {
  'lab':         ('lab/images/results.png', (0.0, 0.0, 0.45, 0.45)),
  'screenshots': ('.static/coupled_plate.png', (0.1, 0.25, 0.75, 0.8)),
}
os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'source'))
out = '.static/cards'
os.makedirs(out, exist_ok=True)
for name, (src, box) in cards.items():
    im = Image.open(src).convert('RGBA')
    bg = Image.new('RGBA', im.size, 'white'); bg.alpha_composite(im); im = bg.convert('RGB')
    w, h = im.size
    if box: im = im.crop((int(box[0]*w), int(box[1]*h), int(box[2]*w), int(box[3]*h)))
    w, h = im.size   # centered W x H crop
    cw, ch = min(w, h*W//H), min(h, w*H//W)
    im = im.crop(((w-cw)//2, (h-ch)//2, (w-cw)//2 + cw, (h-ch)//2 + ch))
    im = im.resize((W, H), Image.LANCZOS)
    im.save(f'{out}/{name}.png', optimize=True)


# Cards of the languages and tools: a short label, on the navy of the site
from PIL import ImageDraw, ImageFont
for name, label in (('userdoc', 'C++'), ('reference', '.h'), ('gmm', 'gmm'),
                    ('python', '.py'), ('matlab', '.m'), ('scilab', '.sce'),
                    ('project', 'git')):
    im = Image.new('RGB', (W, H), '#16324f')
    d = ImageDraw.Draw(im)
    d.rectangle((0, H - 10, W, H), fill='#1f6f78')
    size = min(56, int(0.8*W/(0.6*len(label))))    # as large as it fits
    font = ImageFont.truetype('DejaVuSansMono-Bold.ttf', size)
    d.text((W//2, (H - 10)//2), label, font=font, fill='white', anchor='mm')
    im.save(f'{out}/{name}.png', optimize=True)
