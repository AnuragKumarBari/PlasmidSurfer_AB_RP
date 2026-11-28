#!/usr/bin/env node
/**
 * Automated frontend smoke test for PlasmidSurfer (`psurfer_fixed/wesbite/index.html`).
 *
 * Usage (from `psurfer_fixed/` or repo root):
 *   node tests/smoke_test.mjs              # runs static/asset checks + Playwright E2E if installed
 *   node tests/smoke_test.mjs --static     # runs zero-dependency JS compilation & asset checks only
 *   node tests/smoke_test.mjs --browser    # requires Playwright (`npm i -D playwright`)
 *
 * When run inside `psurfer_fixed/`, static assets not duplicated in `psurfer_fixed/wesbite/`
 * (`data.js`, `lib/*.js`, `community_*.js`) are automatically served from `../PlasmidSurfer/wesbite/`.
 */

import assert from "node:assert/strict";
import fs from "node:fs";
import http from "node:http";
import path from "node:path";
import vm from "node:vm";
import { fileURLToPath } from "node:url";

const __dirname = path.dirname(fileURLToPath(import.meta.url));
const FIXED_WEB_DIR = path.resolve(__dirname, "..", "wesbite");
const FALLBACK_WEB_DIR = path.resolve(__dirname, "..", "..", "PlasmidSurfer", "wesbite");

const MIME_TYPES = {
  ".html": "text/html; charset=utf-8",
  ".js": "application/javascript; charset=utf-8",
  ".json": "application/json; charset=utf-8",
  ".fasta": "text/plain; charset=utf-8",
  ".fa": "text/plain; charset=utf-8",
  ".png": "image/png",
  ".jpeg": "image/jpeg",
  ".jpg": "image/jpeg"
};

function resolveAsset(relPath) {
  const clean = relPath.replace(/^\/+/, "").split("?")[0] || "index.html";
  const p1 = path.join(FIXED_WEB_DIR, clean);
  if (fs.existsSync(p1) && fs.statSync(p1).isFile()) return p1;
  const p2 = path.join(FALLBACK_WEB_DIR, clean);
  if (fs.existsSync(p2) && fs.statSync(p2).isFile()) return p2;
  return null;
}

function runStaticChecks() {
  console.log("[1/2] Running static syntax, DOM contract, FASTA preset & world.js checks...");

  const indexPath = path.join(FIXED_WEB_DIR, "index.html");
  assert.ok(fs.existsSync(indexPath), `Missing ${indexPath}`);
  const html = fs.readFileSync(indexPath, "utf8");

  // 1. Check required UI control IDs exist
  const requiredIds = [
    "search", "blastBtn", "filterToggle", "filterBadge", "resetView",
    "colorBy", "geneWrap", "gene", "dcj", "labels", "crossEdges",
    "filterBar", "fltVerdict", "fltGene", "fltReplicon", "fltCountry",
    "fltCompartment", "fltCommunity", "fltMobility", "fltYearMin", "fltYearMax",
    "fltLenMin", "fltLenMax", "fltWave", "fltCrossGenera", "fltNoHub",
    "fltCount", "fltZoom", "fltMap", "fltExportTsv", "fltExportCsv", "fltClear",
    "watchlistBar", "canvasTools", "canvasDisplayPopover", "graphZoomIn",
    "graphZoomOut", "dcjPopoverBtn", "dcjChipVal", "exportGraphPng",
    "exportGraphSvg", "asideResizer", "asideToggle", "themeToggle",
    "cbPaletteBtn", "commExplorerBtn", "viewNetworkBtn", "viewScatterBtn",
    "scatterWrap", "scatterToolbar", "scatterX", "scatterY", "scatterJitter",
    "scatterCanvas", "hoverCard",
    "blastModal", "blastDropzone", "blastSeq", "blastQcBar", "blastHistoryBar",
    "blastFile", "blastExampleGroup", "blastExamplePreset", "blastExample",
    "blastMethod", "mashWinnerWrap", "mashWinner", "mashIndivWrap", "mashIndiv",
    "blastMax", "blastMinId", "blastMinCov", "blastNoHub", "blastInDbOnly",
    "blastRun", "blastResults",
    "mapModal", "worldSvg", "mapZoomIn", "mapZoomOut", "mapZoomReset",
    "mapExportSvg", "mapExportPng", "mapList",
    "timeModal", "timeSvg", "timeLegend", "timeTable", "timeExportSvg", "timeExportPng",
    "compareModal", "compareClose", "compareSwap", "compareExportTsv", "compareBody",
    "commModal", "commClose", "commSearchInput", "commMinMembers", "commOnlyWave",
    "commOnlyCross", "commExportTsv", "commCountLabel", "commTableWrap",
    "methodsModal", "methodsClose", "methodsStartTour", "tourBtn", "methodsBtn",
    "tourCard", "tourStepBadge", "tourTitle", "tourBody", "tourPrev", "tourNext", "tourClose"
  ];
  for (const id of requiredIds) {
    assert.ok(
      new RegExp(`id=["']${id}["']`).test(html),
      `Expected element id="${id}" in wesbite/index.html`
    );
  }
  assert.ok(!html.includes("var(--ink)"), "CSS should not reference undefined var(--ink)");

  // 2. Compile inline <script> block to verify zero JS syntax errors
  const inlineMatch = html.match(/<script>\s*(\(function\s*\(\)\s*\{[\s\S]*?\}\)\(\);)\s*<\/script>/);
  assert.ok(inlineMatch, "Could not locate main inline <script> IIFE in index.html");
  new vm.Script(inlineMatch[1], { filename: "wesbite/index.html" });

  // 3. Verify example FASTA presets exist and have expected record counts & lengths
  const exPlasmid = fs.readFileSync(path.join(FIXED_WEB_DIR, "example_query.fasta"), "utf8");
  const plasmidBases = exPlasmid.split(/\r?\n/).filter(l => !l.startsWith(">")).join("").replace(/[^A-Za-z]/g, "");
  assert.equal(plasmidBases.length, 65499, "example_query.fasta should contain 65,499 bp pOXA-48");

  const exGene = fs.readFileSync(path.join(FIXED_WEB_DIR, "example_gene.fasta"), "utf8");
  const geneBases = exGene.split(/\r?\n/).filter(l => !l.startsWith(">")).join("").replace(/[^A-Za-z]/g, "");
  assert.equal(geneBases.length, 798, "example_gene.fasta should contain 798 bp blaOXA-48 CDS");
  assert.ok(geneBases.length >= 100 && geneBases.length <= 5000, "example_gene.fasta must fit BLASTn 100-5000 bp window");

  const exMulti = fs.readFileSync(path.join(FIXED_WEB_DIR, "example_multifasta.fasta"), "utf8");
  const multiRecs = exMulti.trim().split(/^>/m).filter(Boolean);
  assert.equal(multiRecs.length, 2, "example_multifasta.fasta should have 2 FASTA records");

  // 4. Verify world.js centres cover Russia in-bounds and expanded aliases
  const worldPath = path.join(FIXED_WEB_DIR, "world.js");
  const worldCtx = { window: {} };
  vm.runInNewContext(fs.readFileSync(worldPath, "utf8"), worldCtx);
  const centres = worldCtx.window.WORLD_MAP && worldCtx.window.WORLD_MAP.centres;
  assert.ok(centres, "window.WORLD_MAP.centres missing in world.js");
  for (const requiredCountry of [
    "USA", "United Kingdom", "Russia", "China", "Czech Republic", "DR Congo",
    "State of Palestine", "Palestine", "Côte d'Ivoire", "Equatorial Guinea",
    "Central African Republic", "South Sudan", "Cabo Verde", "Eswatini", "Timor-Leste"
  ]) {
    const pt = centres[requiredCountry];
    assert.ok(Array.isArray(pt) && pt.length === 2, `Missing centre for ${requiredCountry}`);
    assert.ok(pt[0] >= 0 && pt[0] <= 1000 && pt[1] >= 0 && pt[1] <= 500, `Out-of-bounds centre for ${requiredCountry}: ${pt}`);
  }

  console.log("  ✓ Static syntax, DOM IDs, FASTA presets, and world.js checks passed.");
}

async function startOverlayServer() {
  const server = http.createServer((req, res) => {
    const file = resolveAsset(req.url || "/");
    if (!file) {
      res.statusCode = 404;
      res.end("Not found");
      return;
    }
    const ext = path.extname(file).toLowerCase();
    res.statusCode = 200;
    res.setHeader("Content-Type", MIME_TYPES[ext] || "application/octet-stream");
    if (req.method === "HEAD") {
      res.end();
      return;
    }
    fs.createReadStream(file).pipe(res);
  });
  await new Promise(resolve => server.listen(0, "127.0.0.1", resolve));
  const addr = server.address();
  return { server, baseUrl: `http://127.0.0.1:${addr.port}` };
}

async function runBrowserSmokeTests(playwright) {
  console.log("[2/2] Running headless Chromium E2E smoke tests...");
  const { server, baseUrl } = await startOverlayServer();
  const browser = await playwright.chromium.launch({ headless: true });
  try {
    const page = await browser.newPage({ viewport: { width: 1400, height: 900 } });

    // 1. Load with URL deep-link parameters (?color=verdict&fcountry=USA)
    await page.goto(`${baseUrl}/?color=verdict&fcountry=USA`, { waitUntil: "networkidle" });
    await page.waitForFunction(() => window.explorer && window.explorer.graph.order > 1000);

    const initCheck = await page.evaluate(() => {
      const ex = window.explorer;
      const sampleVerdictColor = ex.graph.findNode((n, a) => a.verdict === "High concern");
      return {
        nodeCount: ex.graph.order,
        colorByVal: document.getElementById("colorBy").value,
        highConcernColor: ex.graph.getNodeAttribute(sampleVerdictColor, "color"),
        filteredUsaCount: ex.getFilteredNodes().size,
        filterBarHidden: document.getElementById("filterBar").hidden,
        exampleVisible: !document.getElementById("blastExampleGroup").hidden
      };
    });
    assert.equal(initCheck.nodeCount, 10114, "Expected 10,114 plasmids in graph");
    assert.equal(initCheck.colorByVal, "verdict");
    assert.equal(initCheck.highConcernColor, "#d6332f", "High concern semantic colour should be #d6332f");
    assert.ok(initCheck.filteredUsaCount > 100, "Deep-linked USA country filter should match >100 plasmids");
    assert.equal(initCheck.filterBarHidden, false, "Filter bar should auto-open when URL has active filters");
    assert.equal(initCheck.exampleVisible, true, "Load example preset group should be visible");

    // 2. Verify boolean colouring (`potential_wave`: false -> "no", never "unknown") & continuous gradient (`amr_score`)
    const scaleCheck = await page.evaluate(() => {
      const ex = window.explorer;
      ex.clearFilters();
      const colorSel = document.getElementById("colorBy");

      colorSel.value = "potential_wave";
      ex.recolour();
      const legendWaveText = document.getElementById("legend").textContent;

      colorSel.value = "amr_score";
      ex.recolour();
      const hasGradBar = !!document.querySelector("#legend .grad-bar");
      ex.selectGroup("80–100", true);
      const groupTitle = document.querySelector("#info h2").textContent;
      ex.selectGroup("80–100", true); // clear

      return { legendWaveText, hasGradBar, groupTitle };
    });
    assert.ok(scaleCheck.legendWaveText.includes("no ("), "Boolean false must render as 'no', not 'unknown'");
    assert.ok(!scaleCheck.legendWaveText.includes("unknown"), "potential_wave should have no 'unknown' bucket");
    assert.equal(scaleCheck.hasGradBar, true, "Continuous amr_score scale should render a gradient bar");
    assert.equal(scaleCheck.groupTitle, "80–100", "Clicking continuous range bin should open subset panel");

    // 3. Verify multi-FASTA mock search, Query Family Summary, Highlight hit communities, and 17-col TSV export
    const searchCheck = await page.evaluate(() => {
      const ex = window.explorer;
      ex.setLastResultForTest({
        method: "blastn",
        query_length: 1998,
        record_count: 2,
        multi_query: true,
        min_identity: 90,
        min_coverage: 80,
        before_filter: 3,
        max_hits: 50,
        all_hits: [
          {
            plasmid: "CP139232.1",
            query_id: "contig_1_blaOXA48",
            in_graph: true,
            raw_identity: 100,
            raw_query_cover: 100,
            identity: "100.0",
            query_cover: "100.0",
            mash_dist: "",
            evalue: 0,
            bitscore: 1474,
            subject_length: 185494
          },
          {
            plasmid: "CP139226.1",
            query_id: "contig_2_IncL_backbone",
            in_graph: true,
            raw_identity: 99.8,
            raw_query_cover: 99.5,
            identity: "99.8",
            query_cover: "99.5",
            mash_dist: "",
            evalue: 0,
            bitscore: 2150,
            subject_length: 185434
          },
          {
            plasmid: "NZ_UNMAPPED999.1",
            query_id: "contig_1_blaOXA48",
            in_graph: false,
            raw_identity: 98.5,
            raw_query_cover: 95.0,
            identity: "98.5",
            query_cover: "95.0",
            mash_dist: "",
            evalue: 1e-120,
            bitscore: 1200,
            subject_length: 65000,
            host: "Escherichia coli",
            country: "United Kingdom: England",
            year: "2024"
          }
        ]
      });

      const banner = document.getElementById("queryFamilyBanner");
      const bannerText = banner ? banner.textContent : "";
      const hasQueryDropdown = !!document.getElementById("blastQuerySel");
      const tsv = ex.buildHitsTsv(ex.filterSearchHits({
        all_hits: [
          { plasmid: "CP139232.1", in_graph: true, mash_dist: "0.0010" }
        ]
      }).hits);

      ex.showHitsInGraph(null, true);
      const litComms = ex.getHitCommunities().size;
      const commHighlightActive = ex.isHighlightHitComms();

      return { bannerText, hasQueryDropdown, tsv, litComms, commHighlightActive };
    });

    assert.ok(searchCheck.bannerText.includes("c0 · sub 7129"), "Query Family Summary should identify c0 · sub 7129");
    assert.equal(searchCheck.hasQueryDropdown, true, "Multi-FASTA results should render per-query filter dropdown");
    assert.equal(searchCheck.commHighlightActive, true, "Highlight hit communities mode should activate");
    assert.equal(searchCheck.litComms, 1, "Matched community set should contain 1 community");

    const tsvLines = searchCheck.tsv.trim().split("\n");
    const tsvHeaders = tsvLines[0].split("\t");
    assert.equal(tsvHeaders.length, 17, "Enriched TSV should have 17 columns");
    assert.ok(tsvHeaders.includes("Overall score"), "TSV should include Overall score");
    assert.ok(tsvHeaders.includes("Verdict"), "TSV should include Verdict");
    assert.ok(tsvHeaders.includes("Potential wave"), "TSV should include Potential wave");
    const tsvVals = tsvLines[1].split("\t");
    assert.equal(tsvVals[tsvHeaders.indexOf("Overall score")], "76.5");
    assert.equal(tsvVals[tsvHeaders.indexOf("Verdict")], "High concern");
    assert.equal(tsvVals[tsvHeaders.indexOf("Potential wave")], "false");

    // 4. Verify World Map zoom/pan, expanded normCountry, countryDetail -> Filter graph to country, and Timeline modal
    const mapAndTimelineCheck = await page.evaluate(() => {
      const ex = window.explorer;
      const normCheck = [
        ex.normCountry("USA: California, Los Angeles"),
        ex.normCountry("United Kingdom: Scotland"),
        ex.normCountry("Dem. Rep. Congo"),
        ex.normCountry("Turkiye")
      ];
      ex.showCommunityMap("pling_community_0_subcommunity_7129");
      const boxBefore = ex.getMapBox();
      ex.zoomMapBy(0.5, 520, 120);
      const boxZoomed = ex.getMapBox();
      ex.countryDetail("Spain");
      const filterBtn = document.getElementById("mapFilterGraph");
      const filterBtnText = filterBtn ? filterBtn.textContent.trim() : "";
      filterBtn.click();
      const countryAfterClick = document.getElementById("fltCountry").value;
      const spainNodes = ex.getFilteredNodes().size;

      ex.showTimeline("pling_community_0_subcommunity_7129");
      const timelineOpen = !document.getElementById("timeModal").hidden;
      const timelineBars = document.querySelectorAll("#timeSvg rect.seg").length;

      return {
        normCheck,
        zoomedIn: boxZoomed.w < boxBefore.w,
        filterBtnText,
        countryAfterClick,
        spainNodes,
        timelineOpen,
        timelineBars
      };
    });

    assert.deepEqual(mapAndTimelineCheck.normCheck, ["USA", "United Kingdom", "DR Congo", "Turkey"]);
    assert.equal(mapAndTimelineCheck.zoomedIn, true, "World map zoomMapBy(0.5) should narrow viewBox width");
    assert.ok(mapAndTimelineCheck.filterBtnText.includes("Filter graph to Spain"), "countryDetail should show Filter graph to Spain button");
    assert.equal(mapAndTimelineCheck.countryAfterClick, "Spain", "Clicking Filter graph to Spain should set #fltCountry");
    assert.ok(mapAndTimelineCheck.spainNodes > 0, "Filtered Spain plasmids should be non-empty");
    assert.equal(mapAndTimelineCheck.timelineOpen, true, "Timeline modal should open");
    assert.ok(mapAndTimelineCheck.timelineBars > 0, "Timeline SVG should draw species segments");

    // 5. Verify Theme/CB-safe palettes, Dashboard, Hover Card, Watchlists, Compare, Community Explorer, Scatterplot, QC, Methods & Tour
    const uxCheck = await page.evaluate(() => {
      const ex = window.explorer;
      document.getElementById("timeModal").hidden = true;
      ex.clearFilters();
      ex.select(null);

      // Dashboard + Legend size key + Hover card
      const hasDashBar = !!document.querySelector("#summary .dash-bar");
      const hasSizeKey = !!document.querySelector("#legend .size-key");
      const hoverHtml = ex.renderHoverCardHtml("CP139232.1");

      // Theme + CB-safe toggle
      ex.setTheme("dark", false);
      const darkAttr = document.documentElement.dataset.theme;
      document.getElementById("colorBy").value = "verdict";
      ex.setCbSafeMode(true, false);
      const sampleHigh = ex.graph.findNode((n, a) => a.verdict === "High concern");
      const cbHighColor = ex.graph.getNodeAttribute(sampleHigh, "color");
      ex.setCbSafeMode(false, false);
      const stdHighColor = ex.graph.getNodeAttribute(sampleHigh, "color");
      ex.setTheme("light", false);

      // Watchlists + new facets + filtered subset TSV
      ex.applyWatchlistPreset("carb_conj");
      const carbConjCount = ex.getFilteredNodes().size;
      ex.applyWatchlistPreset("wave");
      const waveCount = ex.getFilteredNodes().size;
      const subsetTsv = ex.buildNodesTsv([...ex.getFilteredNodes()].slice(0, 3));
      ex.clearFilters();
      document.getElementById("fltCompartment").value = "human_clinical";
      document.getElementById("fltLenMin").value = "50";
      ex.applyFilters(false);
      const compLenCount = ex.getFilteredNodes().size;
      ex.clearFilters();

      // Compare + shortest path
      const pathRes = ex.shortestGraphPath("CP139232.1", "CP139226.1");
      ex.openCompare("CP139232.1", "CP139226.1");
      const compareOpen = !document.getElementById("compareModal").hidden;
      const compareText = document.getElementById("compareBody").textContent;
      document.getElementById("compareClose").click();

      // Community explorer
      ex.openCommunityExplorer();
      const commOpen = !document.getElementById("commModal").hidden;
      const commRows = document.querySelectorAll("#commTableWrap tbody tr").length;
      document.getElementById("commClose").click();

      // 2D Risk Scatterplot
      ex.setViewMode("scatter");
      const scatterVisible = !document.getElementById("scatterWrap").hidden;
      ex.setViewMode("network");

      // FASTA QC + Methods + Tour
      const qc = ex.analyzeFastaQc(">g\n" + "ACGT".repeat(200), "mash_dist");
      ex.openMethods();
      const methodsOpen = !document.getElementById("methodsModal").hidden;
      document.getElementById("methodsClose").click();
      ex.startTour();
      const tourOpen = !document.getElementById("tourCard").hidden;
      ex.stopTour();

      return {
        hasDashBar, hasSizeKey, hoverHtml, darkAttr, cbHighColor, stdHighColor,
        carbConjCount, waveCount, subsetTsv, compLenCount,
        pathReachable: pathRes.reachable, compareOpen, compareText,
        commOpen, commRows, scatterVisible,
        qcBp: qc.totalBp, qcSuggested: qc.suggestedMethod,
        methodsOpen, tourOpen
      };
    });

    assert.equal(uxCheck.hasDashBar, true, "Empty state should show Dataset Overview Dashboard bar");
    assert.equal(uxCheck.hasSizeKey, true, "Legend should show node-size key");
    assert.ok(uxCheck.hoverHtml.includes("CP139232.1") && uxCheck.hoverHtml.includes("High concern"), "Hover card should format plasmid summary");
    assert.equal(uxCheck.darkAttr, "dark", "Dark theme toggle should set data-theme='dark'");
    assert.equal(uxCheck.cbHighColor, "#d55e00", "CB-safe mode should use Okabe-Ito #d55e00 for High concern");
    assert.equal(uxCheck.stdHighColor, "#d6332f", "Disabling CB-safe mode should restore #d6332f");
    assert.ok(uxCheck.carbConjCount > 0, "Carbapenemase + Conjugative preset should match plasmids");
    assert.ok(uxCheck.waveCount > 0, "Potential Wave Watchlist should match plasmids");
    assert.ok(uxCheck.subsetTsv.split("\n")[0].includes("Compartment"), "Subset TSV should include Compartment column");
    assert.ok(uxCheck.compLenCount > 0, "Compartment + Length kb filters should match plasmids");
    assert.equal(uxCheck.pathReachable, true, "shortestGraphPath should connect CP139232.1 and CP139226.1");
    assert.equal(uxCheck.compareOpen, true, "Compare modal should open");
    assert.ok(uxCheck.compareText.includes("Shared AMR"), "Compare modal should show AMR diff");
    assert.equal(uxCheck.commOpen, true, "Community Explorer modal should open");
    assert.ok(uxCheck.commRows > 50, "Community Explorer should list PLING communities");
    assert.equal(uxCheck.scatterVisible, true, "2D Risk Scatterplot should toggle visible");
    assert.equal(uxCheck.qcBp, 800, "analyzeFastaQc should measure 800 bp");
    assert.equal(uxCheck.qcSuggested, "blastn", "analyzeFastaQc should suggest blastn for 800 bp query");
    assert.equal(uxCheck.methodsOpen, true, "Methods modal should open");
    assert.equal(uxCheck.tourOpen, true, "Guided tour card should open");

    // Keyboard shortcut test ('?' -> Methods modal, 'Escape' -> close)
    await page.keyboard.press("?");
    const shortcutOpened = await page.evaluate(() => !document.getElementById("methodsModal").hidden);
    assert.equal(shortcutOpened, true, "'?' shortcut should open Methods modal");
    await page.keyboard.press("Escape");
    const shortcutClosed = await page.evaluate(() => document.getElementById("methodsModal").hidden);
    assert.equal(shortcutClosed, true, "'Escape' should close Methods modal");

    console.log("  ✓ Headless Chromium E2E smoke tests passed.");
  } finally {
    await browser.close();
    server.close();
  }
}

async function main() {
  const args = new Set(process.argv.slice(2));
  const staticOnly = args.has("--static");
  const requireBrowser = args.has("--browser");

  if (!fs.existsSync( path.join(FALLBACK_WEB_DIR, "data.js") ) && !fs.existsSync( path.join(FIXED_WEB_DIR, "data.js") )) {
    console.warn("Note: data.js not found in wesbite/ or ../PlasmidSurfer/wesbite/; running static checks only.");
    runStaticChecks();
    return;
  }

  runStaticChecks();
  if (staticOnly) return;

  let playwright = null;
  try {
    playwright = await import("playwright");
  } catch (_) {
    if (requireBrowser) {
      console.error("ERROR: --browser was specified, but 'playwright' is not installed (`npm i -D playwright`).");
      process.exit(1);
    }
    console.log("[2/2] Skipping browser E2E suite ('playwright' package not installed; pass --browser after installing playwright).");
    return;
  }

  await runBrowserSmokeTests(playwright);
}

main().catch(err => {
  console.error(err);
  process.exit(1);
});

