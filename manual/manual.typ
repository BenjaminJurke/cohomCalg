#import "style.typ": *
#import "figures.typ": fan
#show: book

#eyebrow[User manual] #h(1fr) #text(size: 12pt, weight: "semibold", fill: copper, version)
#v(6pt)
#rule()
#v(20pt)
#text(size: 60pt, weight: "bold", tracking: -1.5pt, brand)

#text(size: 22pt)[Line bundle cohomology on toric varieties]
#v(4pt)
#text(size: 15pt, fill: slate)[Including complete intersections and vector bundles]

#v(1fr)
#figure(fan, numbering: none, outlined: false,
  alt: "The fan of the third del Pezzo surface. Its six rays in cyclic order are u1, u6, u2, u4, u3, u5. The highlighted rays u1, u2 and u3 are pairwise nonadjacent.")
#align(center)[#text(size: 11pt, fill: slate)[The fan of $upright("dP")_3$. The three highlighted rays give two classes in $H^1$.]]
#v(1fr)

#rule()
#v(8pt)
#text(size: 17pt)[Benjamin Jurke #text(fill: slate)[and] Thorsten Rahn]

#text(size: 12pt, fill: slate)[In collaboration with Ralph Blumenhagen and Helmut Roschy]

#part("User guide")
#heading(outlined: false, bookmarked: true)[Contents] <contents>
Start with a working input file or read the mathematics behind its output. All results come from the command line program.

#navigation()

#include "native.typ"
#include "koszul.typ"
#include "mathematics.typ"
#include "reference.typ"
