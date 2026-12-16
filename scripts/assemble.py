"""Combine refitted panels with the unchanged vector regions of the archived artwork."""
import argparse
from pathlib import Path
import pymupdf as fitz

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'results/v0.20'
VERSIONS = {1:8, 2:4, 4:5}
CLIPS = {1:[(0,0,800,294),(0,294,552,499)],
         2:[(0,0,607,225),(0,494,607,800)],
         4:[(0,0,772,41),(0,41,307,221),(617,41,772,221)]}
CUTS = {1:[(552,294,800,500),(0,499,800,800)],
        2:[(0,225,607,494)],
        4:[(307,41,617,221),(0,221,772,800)]}

def assemble(n):
    with fitz.open(ROOT / f'data/plot_v0.20/Fig{n}/base.pdf') as src, fitz.open() as out:
        rect = src[0].rect
        scale = rect.height / 800
        def region(box):
            return fitz.Rect(*[v*scale for v in box])
        page = out.new_page(width=rect.width, height=rect.height)
        with fitz.open(OUT / f'layers{n}.pdf') as layers:
            page.show_pdf_page(page.rect, layers, 0, keep_proportion=False)
        for box in CUTS[n]:
            src[0].add_redact_annot(region(box), fill=False)
        src[0].apply_redactions(images=0, graphics=0, text=0)
        for box in CLIPS[n]:
            page.show_pdf_page(region(box), src, 0, clip=region(box), keep_proportion=False)
        if n == 4:
            with fitz.open(OUT / 'row3.pdf') as lower:
                page.show_pdf_page(region((0,648/scale,rect.width/scale,800)),lower,0,keep_proportion=False)
        out.save(OUT / f'Figure_{n}_v0.{VERSIONS[n]}.pdf',garbage=4,deflate=True)

if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('figure', type=int, choices=VERSIONS)
    assemble(cli.parse_args().figure)
