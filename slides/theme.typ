#let ink = rgb("#142b3d")
#let muted = rgb("#475e6c")
#let accent = rgb("#087a69")
#let paper = rgb("#f7faf9")
#let pale = rgb("#deeee9")

#let deck(topic, body) = {
  set document(title: topic)
  set text(font: sys.inputs.at("jp-font", default: "Noto Sans CJK JP"), lang: "ja", fill: ink, size: 21pt)
  set par(leading: 0.72em)
  set page(
    width: 12.8in,
    height: 7.2in,
    margin: (x: 0.72in, top: 0.58in, bottom: 0.55in),
    fill: paper,
    numbering: "1",
    number-align: bottom + right,
    footer-descent: 12%,
  )
  body
}

#let callout(body) = block(
  width: 100%, fill: pale, inset: (x: 18pt, y: 15pt), radius: 6pt,
  text(size: 20pt, weight: "bold", fill: ink, body),
)

#let cover(title, subtitle, takeaway) = {
  v(0.42in)
  text(size: 21pt, weight: "bold", fill: accent, subtitle)
  v(0.27in)
  text(size: 42pt, weight: "bold", title)
  v(0.42in)
  callout(takeaway)
}

#let frame(title, body) = {
  pagebreak(weak: true)
  text(size: 33pt, weight: "bold", title)
  v(0.12in)
  line(length: 0.78in, stroke: 3pt + accent)
  v(0.19in)
  body
}

#let compare(left, right) = grid(columns: (1fr, 1fr), gutter: 0.36in, left, right)

#let cellhead(body) = text(size: 21pt, weight: "bold", fill: accent, body)

#let small(body) = text(size: 15pt, fill: muted, body)
