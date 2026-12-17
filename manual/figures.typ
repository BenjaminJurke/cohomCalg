// All drawings use Typst paths, live labels and the compiler's embedded fonts.
#import "style.typ": *
#let dot(x, y, color: teal, r: 3.5pt) = place(top+left, dx: x - r, dy: y - r,
  circle(radius: r, fill: color, stroke: 0.8pt + white))
#let tag(x, y, body, color: ink) = place(top+left, dx: x - 13pt, dy: y - 9pt,
  box(width: 26pt, height: 18pt, align(center+horizon, text(size: 11pt, fill: color, body))))
#let edge(a, b, stroke: 1.15pt + teal) = place(top+left, line(start: a, end: b, stroke: stroke))

// The dP3 fan in a 120-degree lattice basis. Every other ray is in the
// negative support of 1/(u1 u2 u3). The labels follow bin/dP3.in.
#let fan = box(width: 460pt, height: 324pt)[
  #let origin = (230pt, 162pt)
  #let point(i, r) = (230pt + r * calc.cos(60deg * i), 162pt - r * calc.sin(60deg * i))
  #let at(p, body) = place(top + left, dx: p.at(0), dy: p.at(1), body)
  #let dot(p, r, color) = at((p.at(0) - r, p.at(1) - r), circle(radius: r, fill: color))
  #let names = ($u_1$, $u_6$, $u_2$, $u_4$, $u_3$, $u_5$)
  #for i in range(6) {
    let c = (rgb("#cee7df"),rgb("#e1efeb"),rgb("#dce8f0")).at(calc.rem(i, 3))
    place(top + left, polygon(origin, point(i, 138pt), point(i+1, 138pt), fill: c))
  }
  #for i in range(-10, 11) {
    for j in range(-6, 7) {
      let x = 230pt + (i + 0.5*j)*23pt
      if x >= 0pt and x <= 460pt {
        dot((x, 162pt + j*23pt*calc.sin(60deg)), 0.95pt, rgb("#a0bab9"))
      }
    }
  }
  #for i in range(6) {
    for r in (46pt, 92pt, 138pt) {
      place(top + left, line(start: point(i,r), end: point(i+1,r),
        stroke: if r == 138pt { 1.25pt + teal } else { 0.55pt + rgb("#90b9b0") }))
    }
  }
  #for i in range(6) {
    let p = point(i, 138pt)
    let color = if calc.even(i) { copper } else { ink }
    place(top + left, line(start: origin, end: p, stroke: 1.25pt + ink))
    dot(p, 8pt, white)
    dot(p, if calc.even(i) { 6pt } else { 4pt }, color)
    let q = point(i, 164pt)
    at((q.at(0)-13pt, q.at(1)-10pt), box(width: 26pt, height: 20pt, fill: white,
      align(center + horizon, text(fill: color, size: 15pt, names.at(i)))))
  }
  #dot(origin, 4pt, ink)
]

// Project the degree-two simplex to the first two exponents. The third is 2-a-b.
#let lattice = figure(
  alt: "The triangle a, b ≥ 0 and a + b ≤ 2 has three lattice points at b = 0, two at b = 1 and one at b = 2. Each represents one quadratic monomial.",
  numbering: none, outlined: false,
  block(width: 100%, fill: mist, inset: (x: 12pt, y: 6pt))[
    #grid(columns: (142pt, 1fr), align: (center+horizon, left+horizon), gutter: 9pt,
      box(width: 134pt, height: 110pt)[
        #place(top+left, polygon((23pt,91pt), (95pt,91pt), (23pt,19pt), fill: rgb("#c0e0d9")))
        #for i in range(3) {
          let x = 23pt + i*36pt
          let y = 91pt - i*36pt
          edge((x,19pt),(x,91pt),stroke: 0.6pt + hair)
          edge((23pt,y),(95pt,y),stroke: 0.6pt + hair)
          tag(x,102pt,str(i))
          tag(10pt,y,str(i))
        }
        #edge((23pt,19pt),(95pt,91pt),stroke: 1.2pt + copper)
        #edge((23pt,91pt),(114pt,91pt))
        #edge((23pt,91pt),(23pt,6pt))
        #tag(125pt,91pt,$a$)
        #tag(11pt,6pt,$b$)
        #for b in range(3) {
          for a in range(3-b) {
            dot(23pt + a*36pt, 91pt - b*36pt, color: if a+b == 2 { copper } else { teal })
          }
        }
      ],
      [
        #text(weight: "bold", fill: teal)[Six points, six sections]
        #v(3pt)
        Each point $(a,b)$ gives $u_1^a u_2^b u_3^(2-a-b)$. Read the rows from top to bottom.
        #v(3pt)
        #grid(columns: (50pt,1fr), row-gutter: 9pt,
          [$b=2$], [$u_2^2$],
          [$b=1$], [$u_2 u_3, quad u_1 u_2$],
          [$b=0$], [$u_3^2, quad u_1 u_3, quad u_1^2$])
      ])
  ],
)

// Compare the fan in the supplied basis with its abstract simplicial complex.
#let surface = figure(
  alt: "In the dP1 fan the cyclic order is u1, u4, u2, u3. The four two-dimensional cones become the four edges of a square. Opposite vertices u1 and u2, and u3 and u4, are the two minimal nonfaces.",
  numbering: none, outlined: false,
  block(width: 100%, fill: mist, inset: 9pt)[
    #grid(columns: (111pt, 23pt, 111pt, 1fr), gutter: 6pt, align: center+horizon,
      box(width: 105pt, height: 96pt)[
        #let rays = ((82pt,18pt),(52pt,18pt),(22pt,48pt),(52pt,78pt))
        #for p in rays { edge((52pt,48pt), p) }
        #for p in rays { dot(..p) }
        #dot(52pt,48pt, color: ink, r: 2.4pt)
        #tag(93pt,10pt,$u_1$)
        #tag(47pt,7pt,$u_4$)
        #tag(9pt,48pt,$u_2$)
        #tag(52pt,89pt,$u_3$)
      ],
      text(size: 17pt, fill: teal)[$arrow.r$],
      box(width: 105pt, height: 96pt)[
        #let corners = ((82pt,18pt),(22pt,18pt),(22pt,78pt),(82pt,78pt))
        #for i in range(4) {
          edge(corners.at(i),corners.at(i - 1))
        }
        #for i in range(2) {
          edge(corners.at(i), corners.at(i+2), stroke: (paint: copper, thickness: 1pt, dash: "dashed"))
        }
        #for p in corners { dot(..p) }
        #tag(94pt,11pt,$u_1$)
        #tag(10pt,11pt,$u_4$)
        #tag(10pt,85pt,$u_2$)
        #tag(94pt,85pt,$u_3$)
      ],
      align(left)[
        #text(weight: "bold", fill: teal)[From rays to nonfaces]
        #v(3pt)
        Each pair of adjacent rays gives a solid edge. The two dashed diagonals are missing edges. They give exactly the two SR generators.
      ])
  ],
)

#let vertex(x, y, name, accent: false) = place(top+left, dx: x - 9pt, dy: y - 9pt,
  circle(radius: 9pt, fill: white, stroke: 1.1pt + if accent { copper } else { teal })[
    #move(dy: -1.5pt, text(size: 11pt, weight: "bold", name))])
#let graph(extra: false) = box(width: 145pt, height: 83pt)[
  #place(top+left, polygon((15pt,70pt), (45pt,13pt), (75pt,70pt), stroke: 1.6pt + teal, fill: none))
  #vertex(15pt,70pt,[b])#vertex(45pt,13pt,[a])#vertex(75pt,70pt,[c])
  #vertex(119pt,if extra {22pt} else {41pt},[g],accent: true)
  #if extra {vertex(119pt,62pt,[i],accent: true)}
]
#let blowups = figure(
  alt: "An unfilled triangle on a, b and c has one loop. An isolated g gives two connected components. Adding an isolated i gives three components and leaves the loop unchanged.",
  numbering: none, outlined: false,
  block(width: 100%, fill: paper, inset: 10pt)[
    #grid(columns: (1fr, 1fr), gutter: 9pt, align: center,
      [#graph() \ *Four blowups* \ Two components and one loop],
      [#graph(extra: true) \ *Six blowups* \ Three components and one loop])
  ],
)

// The relevant four terms of the long exact cohomology sequence of a quintic.
#let restriction = figure(
  alt: "The long exact sequence goes from zero to the 15 ambient quadrics, then to the 15 quadrics on the quintic, then to zero. Restriction is an isomorphism.",
  numbering: none, outlined: false,
  block(width: 100%, fill: mist, inset: (x: 8pt, y: 13pt))[
    #grid(columns: (1fr, 17pt, 1fr, 32pt, 1fr, 17pt, 1fr), align: center+horizon,
      row-gutter: 8pt,
      [$H^0(X,cal(O)(-3))$], [$arrow.r$], [$H^0(X,cal(O)(2))$],
      text(fill: teal)[$arrow.r.long$], [$H^0(S,cal(O)(2))$], [$arrow.r$], [$H^1(X,cal(O)(-3))$],
      [$arrow.b$], [], [$arrow.b$], [], [$arrow.b$], [], [$arrow.b$],
      [$0$], [$arrow.r$], [$CC^15$], text(fill: teal)[$tilde.eq$], [$CC^15$], [$arrow.r$], [$0$],
    )
  ],
)

// Reflect the Hodge diamond and derive each Betti number from its row.
#let rows = ((1,), (0,0), (0,5,0), (0,0,0,0), (1,1115,4524,1115,1))
#let diamond = rows + rows.slice(0,4).rev()
#let hodge-diamond = figure(
  alt: "Hodge diamond with nonzero entries h00, h40, h04, h44 equal to one, h11 and h33 equal to five, h31 and h13 equal to 1115, and h22 equal to 4524. The Betti numbers are 1, 0, 5, 0, 6756, 0, 5, 0, 1.",
  numbering: none, outlined: false,
  block(width: 100%, fill: mist, inset: 12pt)[
    #grid(columns: (42pt,1fr,70pt), align: center+horizon, row-gutter: 6pt,
      [*$k$*], [*Hodge numbers*], [*$b_k$*],
      ..diamond.enumerate().map(((i, row)) => {
        let shade = if i == 4 { copper } else { ink }
        (text(fill: slate, str(i)),
         grid(columns: (55pt,)*row.len(), align: center,
           ..row.map(x => text(fill: if x == 0 { slate } else { shade },
             weight: if x > 0 { "bold" } else { "regular" }, str(x)))),
         text(fill: shade, weight: "bold", str(row.sum())))
      }).flatten())
  ],
)
