// usage: swift ocr_pdf.swift FILE.pdf [firstPage lastPage]
// OCR of a scanned PDF (no text layer) with macOS PDFKit + Vision. Read-only; prints text per page.
import Foundation
import PDFKit
import Vision
import AppKit

let args = CommandLine.arguments
guard args.count >= 2, let doc = PDFDocument(url: URL(fileURLWithPath: args[1])) else {
    print("cannot open input")
    exit(1)
}
let first = args.count > 2 ? (Int(args[2]) ?? 1) : 1
let last = args.count > 3 ? min(Int(args[3]) ?? doc.pageCount, doc.pageCount) : doc.pageCount
print("[pages in file: \(doc.pageCount)]")
if first <= last {
    for i in first...last {
        guard let page = doc.page(at: i - 1) else { continue }
        let bounds = page.bounds(for: .mediaBox)
        let scale: CGFloat = 3.0
        let w = Int(bounds.width * scale), h = Int(bounds.height * scale)
        let cs = CGColorSpaceCreateDeviceGray()
        guard let ctx = CGContext(data: nil, width: w, height: h, bitsPerComponent: 8, bytesPerRow: 0,
                                  space: cs, bitmapInfo: CGImageAlphaInfo.none.rawValue) else { continue }
        ctx.setFillColor(gray: 1, alpha: 1)
        ctx.fill(CGRect(x: 0, y: 0, width: w, height: h))
        ctx.scaleBy(x: scale, y: scale)
        page.draw(with: .mediaBox, to: ctx)
        guard let img = ctx.makeImage() else { continue }
        let req = VNRecognizeTextRequest()
        req.recognitionLevel = .accurate
        req.usesLanguageCorrection = true
        let handler = VNImageRequestHandler(cgImage: img, options: [:])
        do { try handler.perform([req]) } catch { print("ocr error on page \(i): \(error)") }
        print("\n===== page \(i) =====")
        for o in (req.results ?? []) {
            if let c = o.topCandidates(1).first { print(c.string) }
        }
    }
}
