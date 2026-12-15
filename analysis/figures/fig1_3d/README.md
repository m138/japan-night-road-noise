# Fig. 1: 3D view of the facade model in one street block

1. `shieldA_rec.py osaka in_block.parquet osaka_sources.parquet out_block <core lon/lat>`: the same calculation as `../../facade/shieldA.py`, but it also writes the value of each receiver (unscreened `L0_h*`, with diffraction `L1_h*`). The maximum per building agrees with the tiles of the main run for all 584 buildings (difference 0.0).
2. `export_scene.py` writes scene.json: the street block of Fig. 4a, 300 m × 240 m (EPSG 6690, x 549000–549300, y 3836130–3836370).
3. `export_sub.py scene.json sub.json -100 100 -50 80`: rotates the scene so that the main road runs along x and clips 200 m × 130 m (with point sources and receivers).
4. Open `index.html` (three.js 0.170, `npm install`) through a local http server and render with `node shot.js "<query>" 1800 1200 pa.png` (panel a: add `&mode=L0`). Query used for the figure:
   `scene=sub.json&slab=1&src=1&sr=0.6&az=165&el=40&d=445&tx=3&ty=22&w=1800&h=1200&pts=...`
5. `fig_facade3d.py <dir with pa0.png pa.png proj.txt sub.json> <out.png> [en]` assembles the figure.
