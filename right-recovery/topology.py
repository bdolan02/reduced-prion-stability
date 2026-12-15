"""Static schematic of the closed disks in DISK.md. No trajectory is plotted."""
from html import escape
from pathlib import Path

if not __debug__:
    raise SystemExit('enable assertions')
base = Path(__file__).resolve().parent
assert all((base/name).is_file() for name in ['DISK.md', 'BOTH_ENDS.md'])
ink, sub = '#132d38', '#435e6b'
teal, rust, purple, thin = '#046c60', '#a84125', '#6b509d', '#c3cfd5'
parts = [
    '<svg xmlns="http://www.w3.org/2000/svg" width="1152" height="554" '
    'viewBox="0 0 1152 554" role="img" aria-labelledby="title desc">',
    '<title id="title">Compact global attractor near either fold</title>',
    '<desc id="desc">Inside near either endpoint, the disk is bounded by the attracting '
    'cycle. Its interior saddle cycle sends trajectories toward the equilibrium or the '
    'attracting cycle. At the fold a single cycle bounds the disk. All other points '
    'in that disk tend to equilibrium. On the stable side only the equilibrium remains.'
    '</desc>',
    '<rect width="1152" height="554" fill="#ffffff"/>',
    '<g font-family="Helvetica Neue, Arial, sans-serif" fill="'+ink+'">',
]


def label(x,y,text,size=20,color=ink,weight=400,align='middle'):
    parts.append(f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{weight}" '
                 f'fill="{color}" text-anchor="{align}">{escape(text)}</text>')


def circle(cx,cy,r,color,width,fill='none',dash=False):
    more=' stroke-dasharray="8 6"' if dash else ''
    parts.append(f'<circle cx="{cx}" cy="{cy}" r="{r}" fill="{fill}" '
                 f'stroke="{color}" stroke-width="{width}"{more}/>')


def arrow(start,end,y,color,width=2.4):
    s=1 if end>start else -1
    a=end-s*7
    parts.append(f'<path d="M{start} {y}H{end} M{a} {y-5}L{end} {y}L{a} {y+5}" '
                 f'stroke="{color}" stroke-width="{width}" fill="none" '
                 'stroke-linecap="round" stroke-linejoin="round"/>')


def spokes(x,y,kind):
    parts.append(f'<g transform="translate({x} {y})">')
    for deg in range(0,360,60):
        parts.append(f'<g transform="rotate({deg})">')
        arrow(54 if kind==0 else 97,20,0,teal)
        if kind==0:
            arrow(79,103,0,ink)
        parts.append('</g>')
    parts.append('</g>')


label(36,42,'The compact global attractor near either fold',29,ink,600,'start')
label(36,76,'Move outward from the interval of failure. At the upper fold γ increases. At the lower fold γ decreases.',
      19,sub,400,'start')
parts.append('<path d="M36 99H1116" fill="none" stroke="'+thin+'" stroke-width="1.5"/>')
centers=[197,576,955]
for j,(x,title,caption) in enumerate(zip(centers,
        ['Two cycles','At the fold','Global attraction'],
        ['Disk with two destinations','Disk with a single rim cycle','One point remains'])):
    label(x,140,title,24,ink,600)
    label(x,169,caption,19,sub)
    if j<2:
        circle(x,310,115,rust if j==0 else purple,4,'#fff2eb' if j==0 else '#edf6f4')
        if j==0:
            circle(x,310,67,ink,3,'#edf6f4',True)
        spokes(x,310,j)
    circle(x,310,8,teal,1,teal)
for x in [386,765]:
    arrow(x-31,x+31,310,sub,2)
for x,title,color,style in [(47,'Equilibrium',teal,0),(280,'Saddle cycle',ink,1),
                             (521,'Attracting cycle',rust,2),(817,'Fold cycle',purple,3)]:
    if style==0:
        circle(x,474,7,teal,1,teal)
    else:
        more=' stroke-dasharray="8 6"' if style==1 else ''
        parts.append(f'<path d="M{x-15} 474h30" stroke="{color}" fill="none" stroke-width="4"{more}/>')
    label(x+27,481,title,20,ink,400,'start')
label(36,526,'Schematic near the certified endpoints only. Arrows inside each disk indicate forward destinations.',
      18,sub,400,'start')
parts.append('</g></svg>')
print('\n'.join(parts))
