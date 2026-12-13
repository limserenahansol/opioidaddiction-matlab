r"""render_nospace_uno.py - render a deck to PDF (+ one PNG per slide) with LibreOffice, with LibreOffice's automatic
space between Asian and Latin characters turned OFF (paragraph property ParaIsCharacterDistance = False on every
paragraph of every shape, group and table cell), through the UNO API.

Why (2026-12-11): the KR decks' text has no space between Korean and Latin characters ('PR이', '높았고,'), but
LibreOffice adds one when it lays the text out ('PR 이', '높았고 ,'), so the rendered PDF / PNGs read oddly. PowerPoint does
not add it. The pptx files are not changed; only the rendering is.

Run with LibreOffice's own Python (it has the uno module):
  "<DRIVE_X>:\Program Files\LibreOffice\program\python.exe" render_nospace_uno.py DECK.pptx OUTDIR [--png] [--profile DIR]
OUTDIR gets DECK.pdf and, with --png, slide1.png ... slideN.png (1920 x 1080). --profile = a LibreOffice profile folder
of its own (default: OUTDIR\_lo_profile), so it never touches the user's LibreOffice or another running render.
"""
import os
import subprocess
import sys
import time

import uno
from com.sun.star.beans import PropertyValue

SOFFICE = r"<DRIVE_X>:\Program Files\LibreOffice\program\soffice.exe"


def pv(name, value):
    p = PropertyValue()
    p.Name = name
    p.Value = value
    return p


def set_paragraphs(text_obj):
    """ParaIsCharacterDistance = False on every paragraph of one text; returns the number of paragraphs set"""
    n = 0
    e = text_obj.createEnumeration()
    while e.hasMoreElements():
        p = e.nextElement()
        try:
            p.ParaIsCharacterDistance = False
            n += 1
        except Exception:
            pass
    return n


def fix_shape(shape):
    n = 0
    if shape.supportsService("com.sun.star.drawing.GroupShape"):
        for i in range(shape.getCount()):
            n += fix_shape(shape.getByIndex(i))
        return n
    if shape.supportsService("com.sun.star.drawing.TableShape"):
        model = shape.Model
        for r in range(model.Rows.Count):
            for c in range(model.Columns.Count):
                n += set_paragraphs(model.getCellByPosition(c, r).Text)
        return n
    try:
        text = shape.Text
    except Exception:
        return 0
    return set_paragraphs(text) if text is not None else 0


def main(argv):
    deck = os.path.abspath(argv[1])
    outdir = os.path.abspath(argv[2])
    png = "--png" in argv
    prof = argv[argv.index("--profile") + 1] if "--profile" in argv else os.path.join(outdir, "_lo_profile")
    os.makedirs(outdir, exist_ok=True)
    os.makedirs(prof, exist_ok=True)
    pipe = "lo_nospace_%d" % os.getpid()
    proc = subprocess.Popen([SOFFICE, "-env:UserInstallation=" + uno.systemPathToFileUrl(prof), "--headless",
                             "--invisible", "--norestore", "--nolockcheck", "--nodefault",
                             "--accept=pipe,name=%s;urp;StarOffice.ComponentContext" % pipe])
    local = uno.getComponentContext()
    resolver = local.ServiceManager.createInstanceWithContext("com.sun.star.bridge.UnoUrlResolver", local)
    ctx = None
    for _ in range(240):
        try:
            ctx = resolver.resolve("uno:pipe,name=%s;urp;StarOffice.ComponentContext" % pipe)
            break
        except Exception:
            time.sleep(0.5)
    if ctx is None:
        proc.kill()
        raise SystemExit("LibreOffice did not start")
    smgr = ctx.ServiceManager
    desktop = smgr.createInstanceWithContext("com.sun.star.frame.Desktop", ctx)
    doc = desktop.loadComponentFromURL(uno.systemPathToFileUrl(deck), "_blank", 0, (pv("Hidden", True),))
    pages = doc.DrawPages
    n = 0
    for i in range(pages.Count):
        page = pages.getByIndex(i)
        for j in range(page.Count):
            n += fix_shape(page.getByIndex(j))
    stem = os.path.splitext(os.path.basename(deck))[0]
    pdf = os.path.join(outdir, stem + ".pdf")
    doc.storeToURL(uno.systemPathToFileUrl(pdf), (pv("FilterName", "impress_pdf_Export"),))
    if png:
        exp = smgr.createInstanceWithContext("com.sun.star.drawing.GraphicExportFilter", ctx)
        fd = uno.Any("[]com.sun.star.beans.PropertyValue", (pv("PixelWidth", 1920), pv("PixelHeight", 1080)))
        for i in range(pages.Count):
            exp.setSourceDocument(pages.getByIndex(i))
            args = (pv("URL", uno.systemPathToFileUrl(os.path.join(outdir, "slide%d.png" % (i + 1)))),
                    pv("MediaType", "image/png"), pv("FilterData", fd))
            uno.invoke(exp, "filter", (args,))
    n_slides = pages.Count
    doc.close(True)
    try:
        desktop.terminate()
    except Exception:
        pass
    try:
        proc.wait(timeout=90)
    except Exception:
        proc.kill()
    print("slides %d | paragraphs set %d | %s" % (n_slides, n, pdf))


if __name__ == "__main__":
    main(sys.argv)
