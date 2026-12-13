# Identifying the orbit at 1/640

[bdolan02](https://github.com/bdolan02) · 13 December 2026 · AI-assisted mathematics with OpenAI Codex (GPT-6)

The attracting orbit certified by `seeds/start.txt` is the orbit of the earlier [uniform return tube](https://github.com/bdolan02/reduced-prion-stability/blob/ef90c84d6d3ed4a24b3b17d0d1f2c80424bbd5c3/witness-line/TRANSITION.md) at $\gamma=1/640$. The argument uses chart membership and contraction. Matching decimal periods alone would be insufficient.

Take row 00 of [Taprooted’s pinned data](https://github.com/Taprooted/left-to-solve-biology/blob/e2fc29dfea55206ed4139745317676f892623c62/proofs/prion-general-incidence-global-stability.lean#L1731). Write the chart as $C(s)+rU(s)\xi+wV(s)\eta$, where $r=3/256$ and $w=3/1024$. Here $r$ denotes a chart width. For any $z=(-1,H_0,y_0)$ in the full start box of radius $10^{-22}$, write $d=z-C(s)$. With $[a,b]=a_H b_y-a_y b_H$, put
$$
 J=[U,V],\qquad X=[d,V],\qquad Y=[U,d],\qquad
 R=d_x J-U_x X-V_x Y.
$$
Let $l=.126131387$ and $h=.126131388$. Exact rational interval evaluation by [row00.py](row00.py) gives
$$
 R(l)<-10^{-13},\qquad R(h)>10^{-13},\qquad
 J>3/1000,\qquad |X|<10^{-5}rJ,\quad |Y|<10^{-5}wJ
$$
with the last three bounds on $[l,h]$. At an intermediate zero, $\xi=X/(rJ)$ and $\eta=Y/(wJ)$ give exactly the specified $z$ by Cramer's rule. Both coordinates are strictly inside the square.

Start the tube trajectory there. Its images on the incoming face of row 00 converge to the unique fixed point by the earlier contraction. Those images also lie on the compact periodic orbit of the shooting solution, by uniqueness for the ODE. The orbit therefore contains that fixed point, so the two periodic trajectories agree up to a shift in time. This argument needs no global injectivity of the charts. It gives no connection to cycles at other parameters.

Run from the continuation directory with

```sh
python3 -I -B row00.py /path/to/pinned-source.lean seeds/start.txt
```

The script reads only coefficient data. SHA-256 digests pin both input files. The proof uses the earlier uniform tube result as a premise.
