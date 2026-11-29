// usage: osascript -l JavaScript pdftext.js FILE.pdf [firstPage lastPage]   (1-based, inclusive)
// Prints the text layer of a local PDF with macOS PDFKit. Read-only; the PDF is treated as data.
ObjC.import('PDFKit');
ObjC.import('Foundation');
function run(argv) {
  var path = argv[0];
  var doc = $.PDFDocument.alloc.initWithURL($.NSURL.fileURLWithPath(path));
  if (!doc || doc.isNil()) return 'ERROR: cannot open ' + path;
  var n = doc.pageCount;
  var a = argv.length > 1 ? parseInt(argv[1]) : 1;
  var b = argv.length > 2 ? parseInt(argv[2]) : n;
  if (b > n) b = n;
  var out = ['[pages in file: ' + n + ']'];
  for (var i = a; i <= b; i++) {
    var pg = doc.pageAtIndex(i - 1);
    var s = pg.string;
    out.push('\n===== pdf page ' + i + ' =====\n' + (s && !s.isNil() ? s.js : ''));
  }
  return out.join('\n');
}
