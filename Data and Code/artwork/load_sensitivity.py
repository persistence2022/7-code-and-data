import argparse
import csv
import io
import os
from pathlib import Path

import pymupdf
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor

W, H = 510.24, 303.
INK = '#182839'
PALE = '#BECFD9'
BLUE, ORANGE, GREEN = '#00649B', '#B6440B', '#00836A'
PAIRS = ('Design', 'A24', 'A20MATCH')
LABELS = ('Design', 'A24', 'A20')
FAMILIES = ('C34', 'C45', 'Adjacent', 'Opposite')
LOADS = ('Moment', 'Thrust')
N = 15 * 6**6


def read(path):
    with path.open(encoding='utf-8-sig', newline='') as src:
        return list(csv.DictReader(src))


def collect(root):
    d = root / 'extension' / 'results'
    crossings = read(d / 'family_critical.csv')
    sweep = read(d / 'load_sweep.csv')
    assert len(crossings) == 30 and len(sweep) == 54
    bounds = {(r['loading'], r['pair'], r['family']): r for r in crossings}
    rows = {(r['loading'], r['pair'], float(r['s'])): r for r in sweep}
    margins, levels = {}, {}
    for load in LOADS:
        for pair in PAIRS:
            a = float(bounds[load, pair, 'All']['upper'])
            for family in FAMILIES:
                b = float(bounds[load, pair, family]['lower'])
                assert b > a
                margins[load, pair, family] = 1e6*(b-a)/(b+a)
            c = min(float(bounds[load, pair, key]['lower']) for key in FAMILIES[-2:])
            for j in range(1, 10):
                row = rows[load, pair, j/10]
                assert abs(float(row['multiplier']) - a - j*(c-a)/10) < 1e-12
                counts = [int(row['flips_'+str(i)]) for i in range(1, 8)]
                assert min(counts) >= 0 and max(counts) <= N
                winners = '/'.join(str(i+1) for i, n in enumerate(counts) if n == max(counts))
                levels[load, pair, j] = (winners, 100*max(counts)/N)
    return margins, levels


def shade(v):
    light, dark = (242, 248, 250), (0, 93, 143)
    assert 0 <= v <= 50
    return '#%02x%02x%02x' % tuple(round(x + v/50*(y-x)) for x, y in zip(light, dark))


def text(c, x, y, val, size=9.5, face='Regular', align='left', ink=INK):
    c.setFont(face, size)
    c.setFillColor(HexColor(ink))
    fun = dict(left=c.drawString, right=c.drawRightString, centre=c.drawCentredString)
    fun[align](x, H-y, str(val))


def line(c, x1, y1, x2, y2, color=INK, width=.64):
    c.setStrokeColor(HexColor(color))
    c.setLineWidth(width)
    c.line(x1, H-y1, x2, H-y2)


def rect(c, x, y, w, h, color):
    c.setFillColor(HexColor(color))
    c.rect(x, H-y-h, w, h, stroke=0, fill=1)


def mark(c, x, y, i):
    if i == 0:
        c.setFillColor(HexColor(BLUE))
        c.circle(x, H-y, 2.6, stroke=0, fill=1)
    elif i == 1:
        rect(c, x-2.5, y-2.5, 5, 5, ORANGE)
    else:
        path = c.beginPath()
        path.moveTo(x, H-y+3.2)
        path.lineTo(x-3.1, H-y-2.5)
        path.lineTo(x+3.1, H-y-2.5)
        path.close()
        c.setFillColor(HexColor(GREEN))
        c.drawPath(path, stroke=0, fill=1)


def upper(c, x, col, margins):
    load = LOADS[col]
    text(c, x+3, 12, ('(a)', '(b)')[col], 12, 'Bold')
    for i, offset in enumerate([58, 128, 189]):
        mark(c, x+offset, 9, i)
        text(c, x+offset+7, 12, LABELS[i], 9.7)
    ax = x+47
    def at(v):
        assert 0 <= v <= 170
        return ax + 197*v/170
    for tick in range(0, 161, 40):
        line(c, at(tick), 20, at(tick), 124, PALE, .48)
        line(c, at(tick), 124, at(tick), 127)
        text(c, at(tick), 136, tick, 9.3, align='centre')
    for j, family in enumerate(FAMILIES):
        y = 33 + 26*j
        text(c, ax-5, y+3.4, ('3–4', '4–5', 'Adjacent', 'Opposite')[j], 9.6, align='right')
        if j:
            line(c, ax, y-13, at(170), y-13, '#DAE3E9', .47)
        for i, pair in enumerate(PAIRS):
            mark(c, at(margins[load, pair, family]), y+7*(i-1), i)
    line(c, ax, 20, ax, 124)
    line(c, ax, 124, at(170), 124)
    text(c, ax+98.5, 149, 'Range perturbation bound (ppm)', 10, align='centre')


def lower(c, x, col, levels):
    load = LOADS[col]
    text(c, x+3, 168, ('(c)', '(d)')[col], 12, 'Bold')
    text(c, x+44, 168, 'Decision reversals (%)', 9.6)
    for k in range(51):
        rect(c, x+147+1.84*k, 160, 1.89, 6, shade(k))
    for k in (0, 25, 50):
        text(c, x+148+1.84*k, 176, k, 8.6, align='centre')
    ax, step = x+35, 23.5
    for i, pair in enumerate(PAIRS):
        y = 180+31*i
        text(c, ax-4, y+18, LABELS[i], 9.7, align='right')
        for j in range(1, 10):
            xx = ax + (j-1)*step
            label, rate = levels[load, pair, j]
            ink = INK if rate < 32 else '#FFFFFF'
            rect(c, xx, y, step-1, 30, shade(rate))
            xp = xx+(step-1)/2
            assert pdfmetrics.stringWidth(label,'Bold',9.2) < step-1
            text(c, xp, y+12.3, label, 9.2, 'Bold', 'centre', ink)
            text(c, xp, y+24, f'{rate:.1f}', 9.2, 'Regular', 'centre', ink)
            if i == 2:
                text(c, xp, 284, f'{j/10:.1f}', 9.1, align='centre')
    text(c, ax+step*4.5-5, 298, 'Relative load position,', 10, align='centre')
    text(c, ax+step*4.5+43, 298, 's', 10, 'Italic')


def render(root, output, fonts):
    margins, levels = collect(root)
    for face, font in [('Regular','times.ttf'), ('Bold','timesbd.ttf'), ('Italic','timesi.ttf')]:
        pdfmetrics.registerFont(TTFont(face, str(fonts / font)))
    buf = io.BytesIO()
    c = Canvas(buf, pagesize=(W, H), invariant=1)
    for col in range(2):
        upper(c, 260*col, col, margins)
        lower(c, 260*col, col, levels)
    c.showPage()
    c.save()
    output.mkdir(exist_ok=True, parents=True)
    with pymupdf.open(stream=buf.getvalue(), filetype='pdf') as doc:
        doc.set_metadata({})
        plot = doc[0]
        assert not plot.get_images()
        (output / 'Figure_9.pdf').write_bytes(doc.tobytes(garbage=4, deflate=True, no_new_id=True))
        (output / 'Figure_9.svg').write_text(plot.get_svg_image(text_as_path=1), encoding='utf-8')
        plot.get_pixmap(dpi=600).save(output / 'Figure_9.png')


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--data-root', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--fonts', type=Path, default=Path(os.environ.get('WINDIR', 'C:/Windows'))/'Fonts')
    args = parser.parse_args()
    render(args.data_root, args.output, args.fonts)
