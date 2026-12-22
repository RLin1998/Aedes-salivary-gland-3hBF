"""Merge two vector panels in a temporary directory, preserving all text."""
from pathlib import Path
import sys
from pypdf import PdfReader, PdfWriter, Transformation

base=Path(sys.argv[1])
original=base/'Figure3_ABCD.pdf'
dest=base/'Figure3_with_E.pdf'
assert dest.resolve()!=original.resolve()
panels=PdfReader(original).pages[0]
new=PdfReader(base/'Figure3E.pdf').pages[0]
width,height=float(panels.mediabox.width),float(panels.mediabox.height)
assert (width,height)==(595,497) and float(new.mediabox.width)==301
# Align E with the left edge of C and the right edge of A including its legend.
dy=float(new.mediabox.height)-17+20
left=33-4  # Panel E's 4 pt inset places the letter on the same baseline in x as C.
writer=PdfWriter()
target=writer.add_blank_page(width=width,height=height+dy)
target.merge_transformed_page(panels,Transformation().translate(tx=0,ty=dy))
target.merge_transformed_page(new,Transformation().translate(tx=left,ty=20))
writer.add_metadata({'/Title':'Figure 3. RNA and protein leading edges, localization and RT-qPCR'})
writer.write(str(dest))
print(dest)
