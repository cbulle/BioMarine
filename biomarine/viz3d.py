"""Scènes 3D Three.js, générées en Python puis affichées dans Streamlit (iframe).

Python prépare les données (coordonnées, couleurs, textes) et les injecte en JSON dans
une page HTML ; Three.js (WebGL) dessine la scène dans le navigateur.

Deux scènes :
  - pcoa_scene  : nuage de points 3D de la PCoA (une sphère par séquence)
  - helix_scene : double hélice d'ADN de forme B construite base par base
"""
import json
import math

THREE_VERSION = "0.170.0"

# Palette catégorielle (ordre fixe, validé daltonisme) + gris neutres
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600"]
GREY_OTHER = "#8a8a8a"
GREY_UNKNOWN = "#c2c2c2"
BASE_COLORS = {"A": SERIES[0], "T": SERIES[1], "G": SERIES[2], "C": SERIES[3], "N": GREY_UNKNOWN}

_HEAD = """<!DOCTYPE html><html><head><meta charset="utf-8">
<style>
  :root { --surface:#ffffff; --ink:#191919; --ink2:#666666; --line:#e7e7e7; }
  @media (prefers-color-scheme: dark) {
    :root { --surface:#191919; --ink:#efefef; --ink2:#9c9c9c; --line:#303030; } }
  html,body { margin:0; height:100%; background:var(--surface); color:var(--ink);
              font:13px system-ui,-apple-system,"Segoe UI",sans-serif; overflow:hidden; }
  #c { position:absolute; inset:0; }
  .panel { position:absolute; background:color-mix(in srgb,var(--surface) 88%,transparent);
           border:1px solid var(--line); border-radius:8px; padding:8px 10px; }
  #legend { top:10px; left:10px; } #legend div { display:flex; align-items:center; gap:6px; margin:2px 0; }
  .sw { width:10px; height:10px; border-radius:50%; display:inline-block; }
  #tip { position:absolute; pointer-events:none; display:none; max-width:280px; line-height:1.4;
         background:var(--surface); border:1px solid var(--line); border-radius:6px; padding:6px 8px;
         box-shadow:0 2px 8px rgba(0,0,0,.15); }
  #help { bottom:10px; left:10px; color:var(--ink2); font-size:12px; }
  #btn { top:10px; right:10px; cursor:pointer; color:var(--ink); }
  .axl { color:var(--ink2); font-size:12px; position:absolute; pointer-events:none; }
</style>
<script type="importmap">{"imports":{
  "three":"https://cdn.jsdelivr.net/npm/three@__V__/build/three.module.js",
  "three/addons/":"https://cdn.jsdelivr.net/npm/three@__V__/examples/jsm/"}}</script>
</head><body><div id="c"></div><div id="tip"></div>
""".replace("__V__", THREE_VERSION)

# Code commun : scène, caméra, contrôles orbitaux, survol par lancer de rayon (raycasting)
_COMMON_JS = """
import * as THREE from 'three';
import { OrbitControls } from 'three/addons/controls/OrbitControls.js';
const dark = matchMedia('(prefers-color-scheme: dark)').matches;
const box = document.getElementById('c');
const renderer = new THREE.WebGLRenderer({ antialias: true });
renderer.setPixelRatio(devicePixelRatio);
renderer.setSize(box.clientWidth, box.clientHeight);
box.appendChild(renderer.domElement);
const scene = new THREE.Scene();
scene.background = new THREE.Color(dark ? 0x191919 : 0xffffff);
const camera = new THREE.PerspectiveCamera(45, box.clientWidth / box.clientHeight, 0.1, 5000);
const controls = new OrbitControls(camera, renderer.domElement);
controls.enableDamping = true;
scene.add(new THREE.AmbientLight(0xffffff, 0.75));
const sun = new THREE.DirectionalLight(0xffffff, 1.6); sun.position.set(1, 2, 3); scene.add(sun);
addEventListener('resize', () => {
  camera.aspect = box.clientWidth / box.clientHeight; camera.updateProjectionMatrix();
  renderer.setSize(box.clientWidth, box.clientHeight); });

const ray = new THREE.Raycaster(), mouse = new THREE.Vector2(), tip = document.getElementById('tip');
let hovered = null;
function hover(targets, onEnter, onLeave) {
  renderer.domElement.addEventListener('pointermove', e => {
    const r = renderer.domElement.getBoundingClientRect();
    mouse.set(((e.clientX - r.left) / r.width) * 2 - 1, -((e.clientY - r.top) / r.height) * 2 + 1);
    ray.setFromCamera(mouse, camera);
    const hit = ray.intersectObjects(targets, false)[0];
    const obj = hit ? hit.object : null;
    if (obj !== hovered) { if (hovered) onLeave(hovered); hovered = obj; if (obj) onEnter(obj); }
    if (obj) {
      tip.innerHTML = obj.userData.html; tip.style.display = 'block';
      const x = e.clientX - r.left + 14, y = e.clientY - r.top + 14;
      tip.style.left = Math.min(x, r.width - tip.offsetWidth - 6) + 'px';
      tip.style.top = Math.min(y, r.height - tip.offsetHeight - 6) + 'px';
    } else tip.style.display = 'none';
  });
  renderer.domElement.addEventListener('pointerleave', () => {
    tip.style.display = 'none'; if (hovered) onLeave(hovered); hovered = null; });
}
"""


def _json(obj) -> str:
    return json.dumps(obj, ensure_ascii=False).replace("</", "<\\/")


def pcoa_scene(points: list[dict], groups: list[tuple[str, str, bool]],
               axis_labels: list[str]) -> str:
    """points : [{x,y,z,size,group,html}] ; groups : [(nom, couleur, plein?)] pour la légende."""
    data = {"points": points, "groups": groups, "axes": axis_labels}
    legend = "".join(
        f'<div><span class="sw" style="background:{c};{"" if full else "opacity:.45"}"></span>{g}</div>'
        for g, c, full in groups)
    js = _COMMON_JS + """
const D = __DATA__;
// normalisation : le nuage tient dans un cube de côté ~100
const xs = D.points.flatMap(p => [p.x, p.y, p.z]);
const ext = Math.max(...xs.map(Math.abs)) || 1, S = 50 / ext;
camera.position.set(120, 90, 140);

// axes PC1/PC2/PC3 : traits fins + graduations
const axisMat = new THREE.LineBasicMaterial({ color: dark ? 0x474747 : 0xc2c2c2 });
const labels = [];
[[1,0,0],[0,1,0],[0,0,1]].forEach((v, k) => {
  const g = new THREE.BufferGeometry().setFromPoints([
    new THREE.Vector3(...v.map(c => -60 * c)), new THREE.Vector3(...v.map(c => 60 * c))]);
  scene.add(new THREE.Line(g, axisMat));
  const el = document.createElement('div'); el.className = 'axl'; el.textContent = D.axes[k];
  document.body.appendChild(el); labels.push([el, new THREE.Vector3(...v.map(c => 66 * c))]);
});
const grid = new THREE.GridHelper(120, 12, dark ? 0x303030 : 0xe7e7e7, dark ? 0x303030 : 0xe7e7e7);
grid.position.y = -60; scene.add(grid);

const color = Object.fromEntries(D.groups.map(([g, c, full]) => [g, [c, full]]));
const geo = new THREE.SphereGeometry(1, 24, 16), meshes = [];
for (const p of D.points) {
  const [c, full] = color[p.group];
  const m = new THREE.Mesh(geo, new THREE.MeshStandardMaterial({
    color: c, roughness: .55, transparent: !full, opacity: full ? 1 : .45 }));
  m.position.set(p.x * S, p.y * S, p.z * S);
  m.scale.setScalar(p.size); m.userData = p; scene.add(m); meshes.push(m);
  // ombre portée sur le plan : petit trait vertical, aide à lire la profondeur
  const g = new THREE.BufferGeometry().setFromPoints([m.position.clone(),
            new THREE.Vector3(m.position.x, -60, m.position.z)]);
  scene.add(new THREE.Line(g, new THREE.LineBasicMaterial({ color: c, transparent: true, opacity: .18 })));
}
hover(meshes, o => o.scale.multiplyScalar(1.5), o => o.scale.setScalar(o.userData.size));

let spin = true;
const btn = document.getElementById('btn');
btn.onclick = () => { spin = !spin; btn.textContent = spin ? 'Pause' : 'Reprendre la rotation'; };
const v = new THREE.Vector3();
(function loop() {
  requestAnimationFrame(loop);
  if (spin && !hovered) scene.rotation.y += 0.0025;
  controls.update(); renderer.render(scene, camera);
  for (const [el, p] of labels) {
    v.copy(p).applyEuler(scene.rotation).project(camera);
    el.style.left = (v.x + 1) / 2 * box.clientWidth + 'px';
    el.style.top = (1 - v.y) / 2 * box.clientHeight + 'px';
  }
})();
""".replace("__DATA__", _json(data))
    return (_HEAD + f'<div id="legend" class="panel">{legend}</div>'
            '<div id="btn" class="panel">Pause</div>'
            '<div id="help" class="panel">Glisser : tourner · Molette : zoom · Clic droit : déplacer'
            ' · Survol : détails</div>'
            f'<script type="module">{js}</script></body></html>')


def helix_geometry(seq: str, rise=3.4, bp_per_turn=10.5, radius=10.0, minor_groove_deg=140.0):
    """Coordonnées (en Ångström) d'une ADN de forme B.

    Paire de bases k : hauteur z = k · 3,4 Å, angle θ = k · 360°/10,5 (≈ 34,3°).
    Brin 1 (5'->3') à l'angle θ ; brin 2 (complémentaire, 3'->5') à θ + 140°.
    Ce décalage < 180° crée le petit sillon (côté 140°) et le grand sillon (côté 220°),
    là où les protéines lisent la séquence sans ouvrir la double hélice.
    """
    comp = {"A": "T", "T": "A", "G": "C", "C": "G"}
    twist = 2 * math.pi / bp_per_turn
    off = math.radians(minor_groove_deg)
    out = []
    for k, b in enumerate(seq.upper()):
        t, z = k * twist, k * rise
        out.append({"k": k + 1, "b1": b, "b2": comp.get(b, "N"), "z": round(z, 3),
                    "p1": [round(radius * math.cos(t), 3), round(radius * math.sin(t), 3)],
                    "p2": [round(radius * math.cos(t + off), 3), round(radius * math.sin(t + off), 3)]})
    return out


def helix_scene(seq: str, title: str = "") -> str:
    pts = helix_geometry(seq)
    data = {"pts": pts, "colors": BASE_COLORS, "title": title}
    legend = "".join(f'<div><span class="sw" style="background:{BASE_COLORS[b]}"></span>{b} – {n}</div>'
                     for b, n in [("A", "adénine"), ("T", "thymine"), ("G", "guanine"), ("C", "cytosine")])
    js = _COMMON_JS + """
const D = __DATA__, P = D.pts, H = P[P.length - 1].z;
const z0 = H / 2;                       // on centre l'hélice verticalement
const dist = Math.max(80, 1.9 * H);  // assez loin pour voir toute la fenêtre
camera.position.set(dist * 0.7, 0, dist * 0.7); controls.target.set(0, 0, 0);
const toV = (xy, z) => new THREE.Vector3(xy[0], z - z0, xy[1]);   // axe de l'hélice = axe y

// squelettes sucre-phosphate : tubes lisses passant par chaque nucléotide
for (const [key, col] of [['p1', dark ? 0xbdbdbd : 0x5c5c5c], ['p2', dark ? 0x8a8a8a : 0x9c9c9c]]) {
  const curve = new THREE.CatmullRomCurve3(P.map(p => toV(p[key], p.z)));
  scene.add(new THREE.Mesh(new THREE.TubeGeometry(curve, P.length * 6, 0.9, 8, false),
    new THREE.MeshStandardMaterial({ color: col, roughness: .4, metalness: .1 })));
}
// paires de bases : 2 demi-barreaux colorés qui se rejoignent au centre (liaisons hydrogène)
const targets = [], cyl = new THREE.CylinderGeometry(0.75, 0.75, 1, 12);
const sph = new THREE.SphereGeometry(1.5, 16, 12);
const nH = { A: 2, T: 2, G: 3, C: 3 };
function half(a, b, base, p, strand) {
  const m = new THREE.Mesh(cyl, new THREE.MeshStandardMaterial({ color: D.colors[base], roughness: .5 }));
  const d = new THREE.Vector3().subVectors(b, a);
  m.position.copy(a).addScaledVector(d, .5); m.scale.y = d.length();
  m.quaternion.setFromUnitVectors(new THREE.Vector3(0, 1, 0), d.normalize());
  m.userData.html = `<b>Paire ${p.k}</b> : ${p.b1}–${p.b2}<br>` +
    `brin ${strand} : ${strand === 1 ? p.b1 : p.b2}<br>${nH[p.b1] || '?'} liaisons hydrogène<br>` +
    `hauteur ${p.z.toFixed(1)} Å`;
  scene.add(m); targets.push(m);
}
for (const p of P) {
  const a = toV(p.p1, p.z), b = toV(p.p2, p.z), mid = a.clone().lerp(b, .5);
  half(a, mid, p.b1, p, 1); half(b, mid, p.b2, p, 2);
  for (const [q, c] of [[a, 0xe0e0e0], [b, 0xe0e0e0]]) {     // phosphates
    const s = new THREE.Mesh(sph, new THREE.MeshStandardMaterial({ color: c, roughness: .3 }));
    s.position.copy(q); scene.add(s);
  }
}
// repères 5' et 3'
function tag(text, pos) {
  const el = document.createElement('div'); el.className = 'axl'; el.textContent = text;
  document.body.appendChild(el); return [el, pos];
}
const tags = [tag("5'", toV(P[0].p1, -4)), tag("3'", toV(P[P.length-1].p1, H + 4)),
              tag("3'", toV(P[0].p2, -4)), tag("5'", toV(P[P.length-1].p2, H + 4))];
const grp = new THREE.Group(); scene.children.slice(2).forEach(o => grp.add(o)); scene.add(grp);
hover(targets, o => o.material.emissive.setHex(0x333333), o => o.material.emissive.setHex(0));

let spin = true;
const btn = document.getElementById('btn');
btn.onclick = () => { spin = !spin; btn.textContent = spin ? 'Pause' : 'Reprendre la rotation'; };
const v = new THREE.Vector3();
(function loop() {
  requestAnimationFrame(loop);
  if (spin && !hovered) grp.rotation.y += 0.004;
  controls.update(); renderer.render(scene, camera);
  for (const [el, p] of tags) {
    v.copy(p).applyEuler(grp.rotation).project(camera);
    el.style.left = (v.x + 1) / 2 * box.clientWidth + 'px';
    el.style.top = (1 - v.y) / 2 * box.clientHeight + 'px';
  }
})();
""".replace("__DATA__", _json(data))
    return (_HEAD + f'<div id="legend" class="panel"><b>{title}</b>{legend}</div>'
            '<div id="btn" class="panel">Pause</div>'
            '<div id="help" class="panel">Glisser : tourner · Molette : zoom · Survol d\'une base : détails</div>'
            f'<script type="module">{js}</script></body></html>')
