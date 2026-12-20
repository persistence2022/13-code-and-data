import sys
from pathlib import Path
from pypdf import PdfReader, PdfWriter, Transformation
from pypdf.generic import RectangleObject

def normalize(source, destination, width, height):
    reader = PdfReader(source)
    assert len(reader.pages) == 1, 'A figure must contain exactly one page.'
    page = reader.pages[0]
    old_width = float(page.mediabox.width)
    old_height = float(page.mediabox.height)
    assert abs(width - old_width) <= 3 and abs(height - old_height) <= 3, 'Unexpected canvas difference.'
    page.add_transformation(Transformation().translate((width - old_width) / 2, (height - old_height) / 2))
    page.mediabox = RectangleObject([0, 0, width, height])
    page.cropbox = RectangleObject([0, 0, width, height])
    writer = PdfWriter()
    writer.add_page(page)
    writer.add_metadata({'/Creator': 'MATLAB', '/Title': Path(destination).stem})
    writer.write(destination)

if __name__ == '__main__':
    normalize(sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4]))
