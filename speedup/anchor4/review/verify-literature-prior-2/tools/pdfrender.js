// usage: osascript -l JavaScript pdfrender.js FILE.pdf PAGE OUT.png [scale]
// Renders one page of a local PDF to PNG with macOS PDFKit. Read-only on the PDF; the PDF is treated as data.
ObjC.import('PDFKit');
ObjC.import('AppKit');
function run(argv) {
  var path = argv[0], pageNo = parseInt(argv[1]), out = argv[2];
  var scale = argv.length > 3 ? parseFloat(argv[3]) : 2.5;
  var doc = $.PDFDocument.alloc.initWithURL($.NSURL.fileURLWithPath(path));
  if (!doc || doc.isNil()) return 'ERROR: cannot open ' + path;
  var page = doc.pageAtIndex(pageNo - 1);
  var b = page.boundsForBox($.kPDFDisplayBoxMediaBox);
  var w = Math.round(b.size.width * scale), h = Math.round(b.size.height * scale);
  var img = page.thumbnailOfSizeForBox($.NSMakeSize(w, h), $.kPDFDisplayBoxMediaBox);
  var rep = $.NSBitmapImageRep.imageRepWithData(img.TIFFRepresentation);
  var png = rep.representationUsingTypeProperties($.NSBitmapImageFileTypePNG, $.NSDictionary.dictionary);
  var ok = png.writeToFileAtomically(out, true);
  return (ok ? 'wrote ' : 'FAILED ') + out + ' ' + w + 'x' + h;
}
