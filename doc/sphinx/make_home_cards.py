# Thumbnails of the documentation cards of the home page (160x120 png)
# Usage (from doc/sphinx): python3 make_home_cards.py
import os
from PIL import Image
W, H = 160, 120
# card: (source, crop box in fractions (x0, y0, x1, y1) or None = centered square)
cards = {
  'what':        ('project/images/getfem_structure.png', (0.0, 0.0, 1.0, 0.62)),
  'tutorial':    ('tutorial/images/wheel.png', None),
  'userdoc':     ('.static/cuve_3D_streamlines.png', None),
  'python':      ('python/images/tripod.png', (0.0, 0.0, 0.5, 1.0)),
  'lab':         ('lab/images/results.png', (0.0, 0.0, 0.45, 0.45)),
  'matlab':      ('screenshots/images/helm_k7_P10_gt6.png', (0.1, 0.05, 0.85, 0.95)),
  'scilab':      ('screenshots/images/shape4.png', None),
  'reference':   ('.static/gear.png', None),
  'screenshots': ('.static/tripodvonmiseswithmesh.png', None),
  'whatsnew':    ('screenshots/images/pneu_Q2_vonmises_small.png', None),
  'gmm':         ('.static/gmmlogo.png', (0.0, 0.0, 0.6, 1.0)),
  'project':     ('screenshots/images/fissure_3d_de_traviole.png', None),
  'documenting': ('userdoc/images/getfemusertransition.png', None),
  'download':    ('.static/icon.png', None),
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
