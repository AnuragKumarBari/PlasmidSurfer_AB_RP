#!/usr/bin/env node
// Build wesbite/world.js: the world outline and the centre of every country,
// used by the "world map" pop-ups. Only needs to be re-run if you want a
// different map; it does not depend on the plasmid data.
//
//   npm install world-atlas@2.0.2 topojson-client@3.1.0
//   node scripts/make_world_js.js > wesbite/world.js
//
// Outline: Natural Earth 1:110m (public domain, via world-atlas), Antarctica
// dropped, equirectangular projection in a 1000 x 500 frame.
// Centres: centroid of each country's LARGEST landmass at 1:50m, so France sits
// in Europe rather than being pulled towards French Guiana.
// Antimeridian-crossing polygons (e.g. Russia, Fiji) are wrapped/clamped to the
// Eastern Hemisphere mainland so dots never land outside the 1000 x 500 SVG frame.

const topo = require("topojson-client");
const c50 = require("world-atlas/countries-50m.json");
const c110 = require("world-atlas/countries-110m.json");

const W = 1000, H = 500;
const P = ([lon, lat]) => [(lon + 180) / 360 * W, (90 - lat) / 180 * H];
const polys = g => g.type === "Polygon" ? [g.coordinates] : g.coordinates;

function ringArea(r) {
  let a = 0;
  for (let i = 0; i < r.length - 1; i++) {
    a += r[i][0] * r[i + 1][1] - r[i + 1][0] * r[i][1];
  }
  return a / 2;
}

function ringCentroid(r) {
  let a = 0, x = 0, y = 0;
  for (let i = 0; i < r.length - 1; i++) {
    const k = r[i][0] * r[i + 1][1] - r[i + 1][0] * r[i][1];
    a += k;
    x += (r[i][0] + r[i + 1][0]) * k;
    y += (r[i][1] + r[i + 1][1]) * k;
  }
  if (!a) return r[0];
  return [x / (3 * a), y / (3 * a)];
}

function clampLon(lon) {
  let x = ((lon + 180) % 360 + 360) % 360 - 180;
  if (lon > 180 && x === -180) x = 180;
  return x;
}

function spansAntimeridian(r) {
  let minLon = Infinity, maxLon = -Infinity;
  for (const pt of r) {
    if (pt[0] < minLon) minLon = pt[0];
    if (pt[0] > maxLon) maxLon = pt[0];
  }
  return (maxLon - minLon) > 180 || maxLon > 180 || minLon < -180;
}

// Explicit mainland centroids for countries whose Natural Earth polygon crosses
// the antimeridian so their dot always sits cleanly on the main landmass.
const MAINLAND_CENTROID_OVERRIDES = {
  "Russia": [96.8, 61.9],
  "Fiji": [178.0, -17.7]
};

// ---- country centres (Natural Earth names) ----------------------------------
const centres = {};
for (const f of topo.feature(c50, c50.objects.countries).features) {
  const name = f.properties.name;
  if (MAINLAND_CENTROID_OVERRIDES[name]) {
    centres[name] = P(MAINLAND_CENTROID_OVERRIDES[name]).map(v => Math.round(v * 10) / 10);
    continue;
  }
  const best = polys(f.geometry).reduce((b, p) =>
    Math.abs(ringArea(p[0])) > Math.abs(ringArea(b[0])) ? p : b
  );
  const ring = spansAntimeridian(best[0])
    ? best[0].map(([lon, lat]) => [clampLon(lon), lat])
    : best[0];
  const c = ringCentroid(ring);
  c[0] = Math.max(-180, Math.min(180, c[0]));
  c[1] = Math.max(-90, Math.min(90, c[1]));
  centres[name] = P(c).map(v => Math.round(v * 10) / 10);
}

// PLSDB / pipeline metadata.py spellings -> Natural Earth names
const ALIASES = {
  "USA": "United States of America", "United States": "United States of America",
  "Czech Republic": "Czechia", "Viet Nam": "Vietnam", "Republic of Korea": "South Korea",
  "Korea": "South Korea", "Russian Federation": "Russia", "UK": "United Kingdom",
  "Democratic Republic of the Congo": "Dem. Rep. Congo", "DR Congo": "Dem. Rep. Congo",
  "DRC": "Dem. Rep. Congo",
  "Dominican Republic": "Dominican Rep.",
  "Ivory Coast": "Côte d'Ivoire", "Cote d'Ivoire": "Côte d'Ivoire",
  "Bosnia and Herzegovina": "Bosnia and Herz.", "North Macedonia": "Macedonia",
  "Eswatini": "eSwatini", "Swaziland": "eSwatini",
  "Hong Kong": "China", "Macau": "Macao",
  "Iran, Islamic Republic of": "Iran",
  "Turkiye": "Turkey", "Türkiye": "Turkey", "Lao PDR": "Laos",
  "State of Palestine": "Palestine",
  "Equatorial Guinea": "Eq. Guinea",
  "Central African Republic": "Central African Rep.",
  "South Sudan": "S. Sudan",
  "Cape Verde": "Cabo Verde",
  "East Timor": "Timor-Leste",
  "The Gambia": "Gambia",
  "Burma": "Myanmar",
  "UAE": "United Arab Emirates"
};
for (const [k, v] of Object.entries(ALIASES)) if (centres[v]) centres[k] = centres[v];

// ---- outline path -----------------------------------------------------------
const path = topo.feature(c110, c110.objects.countries).features
  .filter(f => f.properties.name !== "Antarctica")
  .map(f => polys(f.geometry).map(p => p.map(ring => {
    let s = "", prev = null;
    for (const pt of ring) {
      const q = P(pt);
      // a jump across the antimeridian starts a new sub-path instead of a line across the map
      s += (prev && Math.abs(q[0] - prev[0]) > W / 2) ? "M" : (s ? "L" : "M");
      s += q[0].toFixed(1) + "," + q[1].toFixed(1); prev = q;
    }
    return s + "Z";
  }).join("")).join("")).join("");

process.stdout.write(
  `// World outline (Natural Earth 1:110m via world-atlas, public domain) in an equirectangular ${W}x${H} frame,\n` +
  `// and the centre of each country (centroid of its largest landmass, from 1:50m).\n` +
  `// Built by scripts/make_world_js.js.\n` +
  `window.WORLD_MAP = ${JSON.stringify({ w: W, h: H, path, centres })};\n`);

