// Read the same version as the binary and the release tag check. Compile with --root .
#let version = "v" + read("/source/main.cpp").match(
  regex("(?m)^#define\\s+APP_VERSION\\s+\"([0-9.]+[a-z]?)\"")
).captures.first()
#let repo = "https://github.com/BenjaminJurke/cohomCalg"
#let ink = rgb("#162b42")
#let teal = rgb("#00655f")
#let copper = rgb("#9d451e")
#let slate = rgb("#475f71")
#let hair = rgb("#c2d1d2")
#let mist = rgb("#edf5f2")
#let paper = rgb("#f4f6f7")
#let folio(n) = if n < 10 { "0" + str(n) } else { str(n) }
#let unit = state("unit", "")
#let eyebrow(body, color: teal) = text(size: 9.5pt, weight: "semibold",
  tracking: 0.8pt, fill: color, upper(body))
#let rule() = line(length: 100%, stroke: 0.6pt + hair)
#let brand = [cohom#text(fill: teal)[Calg]]

#let book(body) = {
  set document(title: "cohomCalg " + version + " — User manual",
    author: ("Benjamin Jurke", "Thorsten Rahn"),
    description: "Cohomology of line bundles on toric varieties and of bundles on complete intersections",
    keywords: ("cohomCalg", "toric geometry", "sheaf cohomology", "Koszul", "complete intersection", "Hodge numbers", "Stanley–Reisner"))
  set page(paper: "a4", margin: (x: 22mm, top: 24mm, bottom: 23mm),
    header: context if here().page() > 1 [
      #text(size: 12pt, weight: "bold", brand) #h(4pt) #text(size: 9.5pt, fill: slate, version)
      #h(1fr) #eyebrow(unit.get())
      #v(3pt)
      #rule()
    ],
    footer: context if here().page() > 1 [
      #rule()
      #v(4pt)
      #text(size: 9.5pt, fill: slate)[User manual #h(5pt) · #h(5pt) #link(<contents>)[Contents]]
      #h(1fr) #text(size: 10pt, number-width: "tabular", fill: slate)[#folio(here().page()) / #counter(page).final().first()]
    ])
  set text(lang: "en", font: "Libertinus Serif", size: 12pt, fill: ink)
  set par(leading: 0.61em, spacing: 0.85em)
  set list(indent: 5pt, body-indent: 7pt, marker: text(fill: teal)[•])
  set enum(indent: 4pt, body-indent: 6pt)
  show math.equation: set text(font: "New Computer Modern Math")
  show link: set text(fill: teal)
  show raw: set text(font: "Libertinus Mono", fill: ink, slashed-zero: true, tracking: -0.02em)
  // Match the surrounding lowercase height after Typst's 0.8em raw scaling.
  // Reserve the serif cap height so code and prose share a baseline in tables.
  show raw.where(block: false): set text(size: 1.12em, top-edge: 0.73em)
  show raw.where(block: false): it => box(it)
  show raw.where(block: true): set text(size: 10.7pt)
  show raw.where(block: true): it => block(width: 100%, fill: paper, inset: (x: 11pt, y: 9pt),
    above: 9pt, below: 10pt, breakable: false, {
      set par(leading: 0.68em)
      it
    })
  show heading.where(level: 1): it => block(above: 0pt, below: 15pt, sticky: true)[
    #text(size: 25pt, weight: "bold", it.body)
  ]
  show heading.where(level: 2): it => block(above: 16pt, below: 7pt, sticky: true)[
    #text(size: 15pt, weight: "bold", fill: teal, it.body)
  ]
  body
}

// Start a new group of topics. One top-level heading per topic, on its own page.
#let part(name) = {
  unit.update(name)
  pagebreak()
}
#let navigation() = context {
  let prev = none
  for topic in query(heading.where(level: 1, outlined: true)) {
    let loc = topic.location()
    let section = unit.at(loc)
    if section != prev {
      block(above: 14pt, below: 4pt, eyebrow(section))
      prev = section
    }
    block(width: 100%, above: 0pt, below: 0pt, inset: (y: 3.35pt),
      link(loc)[#text(fill: ink, size: 12.5pt, topic.body)
        #box(width: 1fr, inset: (x: 8pt), line(length: 100%, stroke: (thickness: 0.6pt, paint: hair, dash: "dotted")))
        #text(size: 11.5pt, weight: "semibold", number-width: "tabular", fill: teal, folio(loc.page()))])
  }
}

#let lead(body) = block(above: 3pt, below: 14pt)[#text(size: 14pt, fill: slate, body)]
#let caption(body) = block(above: 8pt, below: 8pt)[#set par(leading: 0.5em)
  #text(size: 10.5pt, fill: slate, body)]
#let note(title, body, warn: false) = block(
  width: 100%, above: 12pt, below: 11pt, breakable: false, inset: (x: 13pt, y: 10pt),
  fill: if warn { rgb("#fcf2e9") } else { mist },
  stroke: (left: 2pt + if warn { copper } else { teal }),
)[#text(fill: if warn { copper } else { teal }, weight: "bold", title) #h(2pt) #body]

#let tab(columns, headers, ..cells) = block(
  width: 100%, above: 10pt, below: 10pt, stroke: (bottom: 0.6pt + hair),
)[
  #set text(size: 11.1pt)
  #set par(leading: 0.48em)
  #table(
    columns: columns, stroke: none, inset: (x: 7pt, y: 6pt),
    fill: (_, y) => if y == 0 { ink } else if calc.odd(y) { paper },
    table.header(..headers.map(h => text(fill: white, weight: "bold", h))),
    ..cells.pos())
]
#let see(label) = context link(label)[page #locate(label).page()]
#let arxiv(id) = link("https://arxiv.org/abs/" + id)[arXiv:#id]
