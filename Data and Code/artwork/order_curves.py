import argparse
import csv
import io
import math
import os
from pathlib import Path

import pymupdf
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas


WIDTH, HEIGHT = 510.24, 163.0
TOP, BASE = 21.0, 131.0
INK, PALE, GREY = '#182839', '#CCD9E0', '#647889'
BLUE, ORANGE, WHITE = '#0072B2', '#D55E00', '#FFFFFF'
DASHES, DOTS = (4.8, 2.4), (1.15, 1.8)
SCALES = ('Design', 'A24', 'A20MATCH')
PAIRS = (('Opposite', 'Uniform'), ('Adjacent', 'Opposite'))


def rows(path):
    with path.open(encoding='utf-8-sig', newline='') as src:
        return list(csv.DictReader(src))


def read_data(root):
    source = root / 'spatial_study' / 'results'
    bounds = rows(source / 'order_bounds.csv')
    profiles = rows(source / 'order_profiles.csv')
    assert len(bounds) == 9 and len(profiles) == 1206
    target, lower, curves = {}, {}, {}
    for i, (a, b) in enumerate(PAIRS):
        comparison = [r for r in bounds if (r['LowerClass'], r['UpperClass']) == (a, b)]
        floor, = {100 * float(r['Target']) for r in comparison}
        target[i] = floor
        for j, scale in enumerate(SCALES):
            values = [100 * float(r['LowerRatioExcess']) for r in comparison if r['Scale'] == scale]
            assert len(values) == i + 1 and min(values) >= floor
            lower[i, j] = min(values)
            samples = sorted((float(r['TransformedLoad']), 100 * float(r['LowerRatioExcess']))
                             for r in profiles if (r['LowerClass'], r['UpperClass'], r['Scale']) == (a, b, scale))
            assert len(samples) == 201
            assert all(abs(x - k / 200) < 1e-12 and y >= floor for k, (x, y) in enumerate(samples))
            curves[i, j] = [y for x, y in samples]
    return target, lower, curves


def text(c, x, y, s, size=9.5, align='left', font='Regular'):
    c.setFillColor(HexColor(INK))
    c.setFont(font, size)
    draw = {'left': c.drawString, 'right': c.drawRightString, 'centre': c.drawCentredString}[align]
    draw(x, HEIGHT - y, str(s))


def axis_text(c, x, label):
    c.saveState()
    c.translate(x, HEIGHT - (TOP + BASE) / 2)
    c.rotate(90)
    text(c, 0, HEIGHT, label, 10.2, 'centre')
    c.restoreState()


def load_label(c, x, words):
    segments = [(s, 'Italic' if s == 'λ' else 'Regular') for s in words]
    sizes = [pdfmetrics.stringWidth(s, font, 10.2) for s, font in segments]
    x -= sum(sizes) / 2
    for (s, font), width in zip(segments, sizes):
        text(c, x, 158.3, s, 10.2, font=font)
        x += width


def stroke(c, points, colour=INK, width=0.65, pattern=()):
    path = c.beginPath()
    x, y = points[0]
    path.moveTo(x, HEIGHT - y)
    for x, y in points[1:]:
        path.lineTo(x, HEIGHT - y)
    c.setLineWidth(width)
    c.setStrokeColor(HexColor(colour))
    c.setDash(pattern)
    c.drawPath(path, stroke=1, fill=0)
    c.setDash(())


def marker(c, x, y, colour, square=False, hollow=False, radius=2.35):
    c.setLineWidth(1.15)
    c.setStrokeColor(HexColor(colour))
    c.setFillColor(HexColor(WHITE if hollow else colour))
    if square:
        c.rect(x - radius, HEIGHT - y - radius, 2 * radius, 2 * radius, stroke=int(hollow), fill=1)
    else:
        c.circle(x, HEIGHT - y, radius, stroke=int(hollow), fill=1)


def key(c, x, s, colour, square=False, hollow=False, pattern=()):
    stroke(c, [(x, 9.2), (x + 17, 9.2)], colour, 1.16, pattern)
    if pattern != DOTS:
        marker(c, x + 8.5, 9.2, colour, square, hollow)
    text(c, x + 21.0, 12.4, s, 9.6)


def panel(c, i):
    text(c, 4.5 + 254 * i, 12.9, ('(a)', '(b)')[i], 12.15, font='Bold')


def axes(c, x0, x1, xx, yy, xticks, yticks, grid_x=False):
    for value in xticks:
        x = xx(value)
        if grid_x:
            stroke(c, [(x, TOP), (x, BASE)], PALE, .42)
        stroke(c, [(x, BASE), (x, BASE + 3)])
        text(c, x, BASE + 13.3, f'{value:g}', 9.3, 'centre')
    for value, label in yticks:
        y = yy(value)
        if not grid_x and value != 0:
            stroke(c, [(x0, y), (x1, y)], PALE, .42)
        stroke(c, [(x0 - 3, y), (x0, y)])
        text(c, x0 - 5.5, y + 3.0, label, 9.3, 'right')
    stroke(c, [(x0, TOP), (x0, BASE), (x1, BASE)], width=.73)


def intersections(c):
    panel(c, 0)
    key(c, 54, 'Two knees', BLUE, hollow=True)
    key(c, 151, 'One knee', ORANGE, True, True, DASHES)
    x0, x1 = 41, 244
    xx = lambda x: x0 + (x1 - x0) * x / 2.5
    yy = lambda y: BASE - (BASE - TOP) * y / 1.35
    two = lambda v: min(1.5 * v, .25) + min(.5 * v, 1)
    one = lambda v: min(v, 1)
    axes(c, x0, x1, xx, yy, [i / 2 for i in range(6)], [(j / 4, f'{j / 4:g}') for j in range(6)])
    axis_text(c, 11, 'Normalised response')
    load_label(c, (x0 + x1) / 2, ['Squared load multiplier ', 'λ', '²'])
    for v in (.5, 1.5):
        assert two(v) == one(v)
        stroke(c, [(xx(v), yy(two(v))), (xx(v), BASE)], GREY, .94, DOTS)
    stroke(c, [(xx(v), yy(two(v))) for v in (0, 1/6, 2, 2.5)], BLUE, 1.35)
    stroke(c, [(xx(v), yy(one(v))) for v in (0, 1, 2.5)], ORANGE, 1.35, DASHES)
    for v in (1/6, 2):
        marker(c, xx(v), yy(two(v)), BLUE, hollow=True)
    marker(c, xx(1), yy(one(1)), ORANGE, True, True)
    for v in (.5, 1.5):
        marker(c, xx(v), yy(two(v)), INK, radius=2.65)


def margins(c, target, lower):
    panel(c, 1)
    key(c, 287, 'Adjacent / opposite', ORANGE, True)
    key(c, 397, 'Opposite / uniform', BLUE)
    x0, x1 = 302, 502
    xx = lambda x: x0 + (x1 - x0) * math.log(x / .00155) / math.log(.072 / .00155)
    yy = lambda j: TOP + (j + .5) * (BASE - TOP) / 3
    axes(c, x0, x1, xx, yy, [.002, .005, .01, .02, .05], list(enumerate(('Design', 'A24', 'A20'))), True)
    text(c, (x0 + x1) / 2, 158.3, 'Lower bound on excess (%)', 10.2, 'centre')
    for i, colour in enumerate((BLUE, ORANGE)):
        x = xx(target[i])
        stroke(c, [(x, TOP), (x, BASE)], colour, 1.01, DOTS)
        for j in range(3):
            x_end = xx(lower[i, j])
            assert x < x_end < x1
            stroke(c, [(x, yy(j)), (x_end, yy(j))], colour, 1.38)
            marker(c, x_end, yy(j), colour, i == 1, radius=2.9)


def profile(c, i, target, curves):
    panel(c, i)
    colour = (BLUE, ORANGE)[i]
    square = i == 1
    start = 38 + i * 254
    key(c, start, 'Design', colour, square)
    key(c, start + 65, 'min(A24, A20)', INK, square, True, DASHES)
    key(c, start + 162, 'Floor', GREY, pattern=DOTS)
    x0, x1 = 42 + 258 * i, 244 + 258 * i
    scale = (.112, .028)[i]
    step = (.02, .005)[i]
    xx = lambda x: x0 + (x1 - x0) * x
    yy = lambda y: BASE - (BASE - TOP) * y / scale
    ticks = [(j * step, format(j * step, f'.{2 + i}f') if j else '0') for j in range(6)]
    axes(c, x0, x1, xx, yy, [j / 5 for j in range(6)], ticks)
    axis_text(c, 11 + 254 * i, 'Lower bound on excess (%)')
    load_label(c, (x0 + x1) / 2, ['Transformed load ', 'λ', '/(1 + ', 'λ', ')'])
    stroke(c, [(x0, yy(target[i])), (x1, yy(target[i]))], GREY, 1.08, DOTS)
    for j, ys in enumerate([curves[i, 0], list(map(min, curves[i, 1], curves[i, 2]))]):
        assert max(ys) < scale
        points = [(xx(k / 200), yy(y)) for k, y in enumerate(ys)]
        ink = INK if j else colour
        stroke(c, points, ink, 1.16 if j else 1.34, DASHES if j else ())
        for k in range(10 + 20 * j, 180, 40):
            marker(c, *points[k], ink, square, bool(j), radius=2.08)


def render(root, output, fonts):
    target, lower, curves = read_data(root)
    for face, path in [('Regular', 'times.ttf'), ('Bold', 'timesbd.ttf'), ('Italic', 'timesi.ttf')]:
        pdfmetrics.registerFont(TTFont(face, str(fonts / path)))
    for i, stem in enumerate(('Figure_2', 'Supplementary/Figure_S8')):
        file = output / stem
        file.parent.mkdir(exist_ok=True, parents=True)
        stream = io.BytesIO()
        c = Canvas(stream, pagesize=(WIDTH, HEIGHT), invariant=1)
        if i:
            for j in (0, 1):
                profile(c, j, target, curves)
        else:
            intersections(c)
            margins(c, target, lower)
        c.showPage()
        c.save()
        with pymupdf.open(stream=stream.getvalue(), filetype='pdf') as doc:
            doc.set_metadata({})
            page = doc[0]
            assert not page.get_images()
            file.with_suffix('.pdf').write_bytes(doc.tobytes(garbage=4, deflate=True, no_new_id=True))
            file.with_suffix('.svg').write_text(page.get_svg_image(text_as_path=1), encoding='utf-8')
            page.get_pixmap(dpi=600).save(file.with_suffix('.png'))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--data-root', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--fonts', type=Path, default=Path(os.environ.get('WINDIR', 'C:/Windows')) / 'Fonts')
    args = parser.parse_args()
    render(args.data_root, args.output, args.fonts)
