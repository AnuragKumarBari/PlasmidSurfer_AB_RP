/* PlasmidSurfer full-PLSDB network explorer. Graph-derived components are not PLING types. */
(() => {
  'use strict';

  const $ = id => document.getElementById(id);
  const fmt = n => Number(n).toLocaleString('en-US');
  const escapeHTML = value => String(value ?? '').replace(/[&<>"']/g,
    ch => ({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[ch]));
  const status = text => { $('status').textContent = text; };
  const state = {nodes:[], edges:[], summary:null, attributes:null, lookup:new Map(), components:[],
                 offsets:null, targets:null, distances:null, forest:null,
                 renderer:null, focused:null, view:'overview'};

  async function getJSON(path) {
    const response = await fetch(path);
    if (!response.ok) throw new Error(`${path}: HTTP ${response.status}`);
    const bytes = new Uint8Array(await response.arrayBuffer());
    let text;
    if (bytes[0] === 0x1f && bytes[1] === 0x8b) {
      if (typeof DecompressionStream !== 'function') {
        throw new Error('This browser does not support gzip DecompressionStream.');
      }
      const stream = new Blob([bytes]).stream().pipeThrough(new DecompressionStream('gzip'));
      text = await new Response(stream).text();
    } else {
      text = new TextDecoder().decode(bytes);
    }
    return JSON.parse(text);
  }

  function buildIndexes() {
    const {nodes, edges, summary} = state;
    if (nodes.length !== summary.total_plasmids ||
        edges.length !== summary.visualization_edges) {
      throw new Error('Network records do not agree with the summary.');
    }
    const counts = new Uint32Array(nodes.length);
    const groups = new Map();
    nodes.forEach((node, i) => {
      if (state.lookup.has(node[0])) throw new Error('Duplicate accession: ' + node[0]);
      state.lookup.set(node[0], i);
      if (node[4] === null) return;
      let group = groups.get(node[4]);
      if (!group) {
        group = {id:node[4], count:0, representative:i, highestDegree:-1};
        groups.set(node[4], group);
      }
      group.count++;
      if (node[3] > group.highestDegree) {
        group.highestDegree = node[3];
        group.representative = i;
      }
    });
    for (const [a,b,d] of edges) {
      if (!Number.isInteger(a) || !Number.isInteger(b) || a === b ||
          a < 0 || b < 0 || a >= nodes.length || b >= nodes.length ||
          !Number.isInteger(d) || d < 0 || d > 65535) {
        throw new Error('Invalid visualization edge detected.');
      }
      counts[a]++;
      counts[b]++;
    }
    const offsets = new Uint32Array(nodes.length + 1);
    for (let i=0; i<nodes.length; i++) offsets[i+1] = offsets[i] + counts[i];
    const targets = new Uint32Array(offsets[nodes.length]);
    const distances = new Uint16Array(targets.length);
    const forest = new Uint8Array(targets.length);
    const cursor = offsets.slice(0, -1);
    for (const [a,b,d,f] of edges) {
      let p = cursor[a]++;
      targets[p] = b; distances[p] = d; forest[p] = f ? 1 : 0;
      p = cursor[b]++;
      targets[p] = a; distances[p] = d; forest[p] = f ? 1 : 0;
    }
    state.offsets = offsets;
    state.targets = targets;
    state.distances = distances;
    state.forest = forest;
    state.components = [...groups.values()].sort((a,b) => b.count-a.count || a.id-b.id);
    if (state.components.length !== summary.graph_connected_components_with_edges) {
      throw new Error('Component count does not match the summary.');
    }
  }

  function renderGraph(graph, title, mode, description) {
    if (state.renderer) state.renderer.kill();
    state.exportGraph = graph;
    state.renderer = new Sigma(graph, $('graph'), {
      renderEdgeLabels:false, defaultEdgeColor:'#cad5e3', labelSize:12, zIndex:true
    });
    state.renderer.on('clickNode', ({node}) => {
      const attrs = graph.getNodeAttributes(node);
      if (attrs.kind === 'component') showNeighborhood(attrs.representative);
      else if (attrs.kind === 'plasmid') showNeighborhood(attrs.index);
    });
    state.renderer.on('enterNode', () => { $('graph').style.cursor = 'pointer'; });
    state.renderer.on('leaveNode', () => { $('graph').style.cursor = 'default'; });
    $('graph-title').textContent = title;
    $('graph-mode').textContent = mode;
    status(description);
  }


  const palette = [
    '#2767ac','#d27b32','#249780',
    '#8658ac','#a18a28','#b94d79',
    '#708b40','#a55e45','#258cae'
  ];

  function attr(i) {
    return state.attributes.rows[i];
  }

  function category(i) {
    const mode = $('color-by').value;
    const a = attr(i);

    if (mode === 'species')
      return String(state.nodes[i][1] || 'Unknown').replace(/_/g, ' ');

    if (mode === 'mobility')
      return a[1] || 'Unavailable';

    if (mode === 'replicon') {
      if (!a[2]) return 'Unavailable / unassigned';

      const types = a[2]
        .split(/[,;]/)
        .map(v => v.trim())
        .filter(Boolean);

      return types.length > 1 ? 'Multiple replicons' : types[0];
    }

    const column = {
      amr:6,
      integron:7,
      is:8,
      ta:9
    }[mode];

    const value = a[column];

    if (value === null) return 'Unavailable';
    if (value === 0) return '0 records / loci';
    if (value <= 2) return '1–2 records / loci';
    if (value <= 5) return '3–5 records / loci';

    return '6+ records / loci';
  }

  function colorFor(label) {
    const mode = $('color-by').value;

    if (/^(Unavailable|Unknown)/.test(label))
      return '#a0a9b5';

    if (['amr','integron','is','ta'].includes(mode)) {
      if (label.startsWith('0 ')) return '#bdd5df';
      if (label.startsWith('1–2')) return '#4c91ba';
      if (label.startsWith('3–5')) return '#de9340';
      return '#b34b59';
    }

    if (mode === 'mobility') {
      const value = label.toLowerCase();

      if (value === 'conjugative') return '#2b78bb';
      if (value === 'mobilizable') return '#29a08b';
      if (value === 'non-mobilizable') return '#c88c36';
    }

    let hash = 2166136261;

    for (const char of label) {
      hash ^= char.charCodeAt(0);
      hash = Math.imul(hash, 16777619);
    }

    return palette[(hash >>> 0) % palette.length];
  }

  function legend(graph) {
    const element = $('color-legend');
    element.replaceChildren();

    if (state.view === 'overview') {
      element.textContent =
        'Each overview bubble represents a connected component, not a plasmid. ' +
        'Blue: ≥1,000 plasmids; teal: 100–999; grey: <100. ' +
        'Scientific colors apply in plasmid neighborhoods.';
      return;
    }

    const counts = new Map();

    graph.forEachNode((id, a) => {
      counts.set(a.category, (counts.get(a.category) || 0) + 1);
    });

    const ordered = [...counts].sort(
      (a, b) => b[1] - a[1] || a[0].localeCompare(b[0])
    );

    for (const [name, count] of ordered.slice(0, 12)) {
      const row = document.createElement('div');
      row.className = 'legend-item';

      const icon = document.createElement('i');
      icon.style.backgroundColor = colorFor(name);

      const caption = document.createElement('span');
      caption.textContent = `${name} (${count})`;

      row.append(icon, caption);
      element.append(row);
    }

    if (ordered.length > 12) {
      element.append(document.createTextNode(
        `+ ${ordered.length - 12} more categories`
      ));
    }
  }

  const numOrMissing = n => n === null ? 'Unavailable' : fmt(n);

  function showOverview() {
    // Prevent annotations from a previous selection
    // remaining visible in the overview.
    if (window.PlasmidAnnotationExplorer) {
      window.PlasmidAnnotationExplorer.clear();
    }

    if (!state.summary) return;
    state.focused = null;
    state.view = 'overview';
    const graph = new graphology.Graph({type:'undirected', multi:false});
    const phi = 2.399963229728653;
    state.components.forEach((c, i) => {
      const angle = i * phi;
      const radius = i ? 60 + 15 * Math.sqrt(i) : 0;
      graph.addNode('cc' + c.id, {
        x:radius * Math.cos(angle), y:radius * Math.sin(angle),
        size:Math.min(34, 4 + 2.8 * Math.log1p(c.count)),
        label:c.count >= 100 ? `Component ${c.id} (${fmt(c.count)})` : '',
        color:c.count >= 1000 ? '#1768bc' : c.count >= 100 ? '#139d92' : '#8298ae',
        kind:'component', representative:c.representative
      });
    });
    renderGraph(graph, 'PLING connected-component overview', 'Component view',
      `${fmt(state.components.length)} components shown; ${fmt(state.summary.plasmids_without_reported_relationships)} plasmids without reported links remain searchable. Select a component to open a representative plasmid neighborhood.`);
    legend(graph);
    const top = state.components[0];
    $('details').innerHTML = `<strong>Full cohort:</strong> ${fmt(state.nodes.length)} plasmids<br>` +
      `<strong>Displayed:</strong> ${fmt(state.components.length)} connected-component bubbles<br>` +
      `<strong>Largest component:</strong> ${fmt(top.count)} plasmids<br>` +
      `<strong>Unlinked in source file:</strong> ${fmt(state.summary.plasmids_without_reported_relationships)} plasmids<br>` +
      `<p>Select a bubble, or search for an accession or species. Components are derived from all supplied PLING relationships, regardless of distance; they are <strong>not</strong> official PLING types.</p>`;
  }

  function options() {
    const d = Number($('distance').value);
    const n = Number($('neighbors').value);
    return {maxDistance:Number.isFinite(d) ? Math.min(269,Math.max(0,Math.floor(d))) : 269,
            limit:Number.isFinite(n) ? Math.min(300,Math.max(5,Math.floor(n))) : 80};
  }

  function showNeighborhood(index) {
    // Load the selected plasmid's full annotation records.
    // The annotation explorer handles request cancellation.
    if (
      state.nodes[index] &&
      window.PlasmidAnnotationExplorer
    ) {
      window.PlasmidAnnotationExplorer.load(
        state.nodes[index][0]
      );
    }

    if (!state.summary || index < 0 || index >= state.nodes.length) return;
    const center = state.nodes[index];
    const {maxDistance, limit} = options();
    const candidates = [];
    for (let p=state.offsets[index]; p<state.offsets[index+1]; p++) {
      if (state.distances[p] <= maxDistance) {
        candidates.push({index:state.targets[p], distance:state.distances[p]});
      }
    }
    candidates.sort((a,b) => a.distance-b.distance || a.index-b.index);
    const selected = candidates.slice(0, limit);
    const graph = new graphology.Graph({type:'undirected',multi:false});
    const indices = new Set([index, ...selected.map(n => n.index)]);
    graph.addNode(center[0], {
      x:0, y:0, size:17, color:colorFor(category(index)), category:category(index), label:center[0],
      kind:'plasmid', index, zIndex:3, forceLabel:true
    });
    selected.forEach((neighbor, j) => {
      const node = state.nodes[neighbor.index];
      const angle = (j+1) * 2.399963229728653;
      const radius = 20 + 8 * Math.sqrt(neighbor.distance+1) + 4*Math.sqrt(j+1);
      graph.addNode(node[0], {
        x:radius*Math.cos(angle), y:radius*Math.sin(angle),
        size:3+Math.min(4,Math.log2(1+Number(node[3]))*0.45),
        color:colorFor(category(neighbor.index)),category:category(neighbor.index),
        label:node[0], kind:'plasmid', index:neighbor.index
      });
      graph.addEdge(center[0], node[0], {dist:neighbor.distance, color:'#91b4d7'});
    });
    // Show reduced-network edges between selected neighbors, with a render cap.
    let extra = 0;
    const extraCap = 3000;
    for (const i of indices) {
      for (let p=state.offsets[i]; p<state.offsets[i+1]; p++) {
        if (extra >= extraCap) break;
        const j = state.targets[p];
        if (j <= i || !indices.has(j) || state.distances[p] > maxDistance) continue;
        const a = state.nodes[i][0], b = state.nodes[j][0];
        if (!graph.hasEdge(a,b)) {
          graph.addEdge(a,b,{dist:state.distances[p],color:'#d9e3ed'});
          extra++;
        }
      }
      if (extra >= extraCap) break;
    }
    state.focused = index;
    state.view = 'neighborhood';
    renderGraph(graph, `PLING neighborhood: ${center[0]}`, 'Plasmid view',
      `${fmt(selected.length)} of ${fmt(candidates.length)} eligible neighbors shown from the reduced visualization graph (distance ≤ ${maxDistance}); ${fmt(graph.size)} displayed links. Click another plasmid to explore it.`);
    legend(graph);
    const a = attr(index);
    const hasSourceEdges = Number(center[3]) > 0;
    $('details').innerHTML =
      `<strong>Accession:</strong> ${escapeHTML(center[0])}<br>` +
      `<strong>Species:</strong> ${escapeHTML(String(center[1] || 'Unknown').replace(/_/g,' '))}<br>` +
      `<strong>Length:</strong> ${escapeHTML(center[2] || 'Unknown')} bp<br>` +
      `<strong>Mobility:</strong> ${escapeHTML(a[1]||'Unavailable')}<br>` +
      `<strong>Replicons:</strong> ${escapeHTML(a[2]||'Unavailable / unassigned')}<br>` +
      `<strong>Relaxases:</strong> ${escapeHTML(a[3]||'Unavailable')}<br>` +
      `<strong>MPF type:</strong> ${escapeHTML(a[4]||'Unavailable')}<br>` +
      `<strong>oriT types:</strong> ${escapeHTML(a[5]||'Unavailable')}<br>` +
      `<strong>AMRFinderPlus records:</strong> ${numOrMissing(a[6])}<br>` +
      `<strong>IntegronFinder elements:</strong> ${numOrMissing(a[7])}<br>` +
      `<strong>ISEScan features:</strong> ${numOrMissing(a[8])}<br>` +
      `<strong>Predicted TA loci:</strong> ${numOrMissing(a[9])}<br>` +
      `<strong>PLING relationships in source:</strong> ${fmt(center[3])}<br>` +
      `<strong>Connected component:</strong> ${center[4] === null ? 'No reported relationships' : escapeHTML(center[4])}<br>` +
      `<strong>Neighbors shown:</strong> ${fmt(selected.length)}<br>` +
      `<p>${hasSourceEdges ? 'Displayed edges are a reduced subset; the source may contain additional PLING relationships.' : 'No PLING relationships were reported for this plasmid; this does not establish biological isolation.'}</p>` +
      `<p><a href="catalog.html">Open annotation catalog</a> and search for <strong>${escapeHTML(center[0])}</strong>.</p>`;
  }

  function showSearchResults() {
    const container = $('results');
    container.replaceChildren();
    if (!state.summary) return;
    const q = $('search').value.trim().toLowerCase();
    if (q.length < 2) return;
    const matches = [];
    const exact = state.lookup.get($('search').value.trim());
    if (exact !== undefined) matches.push(exact);
    for (let i=0; i<state.nodes.length && matches.length<12; i++) {
      if (i===exact) continue;
      const n = state.nodes[i];
      if (n[0].toLowerCase().includes(q) || String(n[1]).toLowerCase().includes(q)) matches.push(i);
    }
    if (!matches.length) {
      container.textContent = 'No matching plasmids.';
      return;
    }
    for (const i of matches) {
      const n = state.nodes[i];
      const button = document.createElement('button');
      button.className = 'result';
      const label = document.createElement('strong');
      label.textContent = n[0];
      const sub = document.createElement('small');
      sub.textContent = `${String(n[1] || 'Unknown').replace(/_/g,' ')} · ${fmt(n[3])} source relationships`;
      button.append(label,sub);
      button.addEventListener('click',() => showNeighborhood(i));
      container.append(button);
    }
  }

  async function load() {
    try {
      if (typeof graphology === 'undefined' || typeof Sigma === 'undefined') {
        throw new Error('Graphology or Sigma.js failed to load.');
      }
      status('Loading compressed full-network data...');
      const [nodes,edges,summary,attributes] = await Promise.all([
        getJSON('full_network/v1/nodes.json.gz'),
        getJSON('full_network/v1/edges.json.gz'),
        getJSON('full_network/v1/summary.json'),
        getJSON('full_network/v1/attributes.json.gz')
      ]);
      if (
        attributes.schema_version !== 1 ||
        attributes.row_count !== nodes.length ||
        attributes.columns.length !== 10 ||
        attributes.rows.length !== nodes.length ||
        attributes.rows.some((a,i) => a[0] !== nodes[i][0])
      ) {
        throw new Error('Scientific attributes do not match network nodes');
      }

      state.nodes = nodes;
      state.edges = edges;
      state.summary = summary;
      state.attributes = attributes;
      buildIndexes();
      $('stat-plasmids').textContent=fmt(summary.total_plasmids);
      $('stat-links').textContent=fmt(summary.total_pling_relationships);
      $('stat-connected').textContent=fmt(summary.plasmids_with_reported_relationships);
      $('stat-components').textContent=fmt(summary.graph_connected_components_with_edges);
      showOverview();
    } catch (error) {
      console.error(error);
      status('Network loading failed: ' + error.message + '. Open this page through a local HTTP server, not file://.');
      $('details').textContent='The original live website has not been modified.';
    }
  }

  let searchTimer;
  $('search').addEventListener('input', () => {
    clearTimeout(searchTimer);
    searchTimer = setTimeout(showSearchResults, 140);
  });
  $('search').addEventListener('keydown', event => {
    if (event.key !== 'Enter') return;
    const first = $('results').querySelector('button');
    if (first) { event.preventDefault(); first.click(); }
  });
  $('color-by').addEventListener('change', () => {
    if (state.focused !== null) showNeighborhood(state.focused);
    else showOverview();
  });

  for (const name of ['distance','neighbors']) {
    $(name).addEventListener('change', () => {
      if (state.focused !== null) showNeighborhood(state.focused);
    });
  }
  $('overview').addEventListener('click',showOverview);
  $('reset').addEventListener('click',() => {
    $('search').value=''; $('results').replaceChildren();
    $('distance').value='269'; $('neighbors').value='80'; showOverview();
  });

  // Public navigation interface for external search results.
  // Search similarity and PLING network relationships remain distinct.
  let accessionLookup = null;

  function buildAccessionLookup() {
    if (!Array.isArray(state.nodes) || !state.nodes.length) {
      return false;
    }

    if (accessionLookup) return true;

    const exact = new Map();
    const byBase = new Map();

    state.nodes.forEach((row, index) => {
      const accession = String(row[0] || "").trim().toUpperCase();
      if (!accession) return;

      exact.set(accession, index);

      const base = accession.split(".")[0];
      if (!byBase.has(base)) byBase.set(base, []);
      byBase.get(base).push(index);
    });

    accessionLookup = { exact, byBase };
    return true;
  }

  function resolveAccession(rawAccession) {
    const query = String(rawAccession || "").trim().toUpperCase();

    if (!query) {
      return { status: "empty", query };
    }

    if (!buildAccessionLookup()) {
      return { status: "loading", query };
    }

    if (accessionLookup.exact.has(query)) {
      const index = accessionLookup.exact.get(query);
      return {
        status: "matched",
        match_type: "exact",
        query,
        accession: state.nodes[index][0],
        index
      };
    }

    const base = query.split(".")[0];
    const candidates = accessionLookup.byBase.get(base) || [];

    if (candidates.length === 0) {
      return { status: "not_in_network", query };
    }

    if (candidates.length > 1) {
      return {
        status: "ambiguous_version",
        query,
        candidates: candidates.map(i => state.nodes[i][0])
      };
    }

    const index = candidates[0];

    return {
      status: "matched",
      match_type: "base_accession",
      query,
      accession: state.nodes[index][0],
      index
    };
  }

  function openAccession(rawAccession) {
    const result = resolveAccession(rawAccession);

    if (result.status === "matched") {
      showNeighborhood(result.index);
    }

    return result;
  }


  // Export only the currently displayed PLING neighborhood.
  // Overview bubbles are components, not individual plasmids.
  // No absent or unresolved annotation is converted to zero.
  function snapshotNeighborhood() {
    if (
      state.view !== 'neighborhood' ||
      state.focused === null ||
      !state.exportGraph
    ) {
      throw new Error(
        'Select a plasmid neighborhood before exporting.'
      );
    }

    const graph = state.exportGraph;
    const scientificRows = state.attributes?.rows;

    if (!Array.isArray(scientificRows)) {
      throw new Error('Scientific attributes are not loaded.');
    }

    const numberOrNull = value => {
      if (value === null || value === undefined || value === '') {
        return null;
      }
      const number = Number(value);
      return Number.isFinite(number) ? number : null;
    };

    const nodes = [];
    const edges = [];

    graph.forEachNode((accession, graphAttributes) => {
      if (
        graphAttributes.kind !== 'plasmid' ||
        !Number.isInteger(graphAttributes.index)
      ) {
        throw new Error(
          'Graph contains a non-plasmid node. ' +
          'Neighborhood export cannot continue.'
        );
      }

      const index = graphAttributes.index;
      const row = state.nodes[index];
      const annotations = scientificRows[index];

      if (
        !row ||
        !annotations ||
        row[0] !== accession ||
        annotations[0] !== accession
      ) {
        throw new Error(
          'Node and scientific annotation accession mismatch.'
        );
      }

      nodes.push({
        accession: row[0],
        species: row[1] || null,
        length_bp: numberOrNull(row[2]),
        source_pling_relationship_count: numberOrNull(row[3]),
        connected_component_id: row[4] ?? null,
        is_focal_plasmid: index === state.focused,

        predicted_mobility: annotations[1] ?? null,
        replicons: annotations[2] ?? null,
        relaxase_types: annotations[3] ?? null,
        mpf_type: annotations[4] ?? null,
        orit_types: annotations[5] ?? null,

        amrfinder_record_count: numberOrNull(annotations[6]),
        integron_element_count: numberOrNull(annotations[7]),
        isescan_feature_count: numberOrNull(annotations[8]),
        ta_distinct_loci: numberOrNull(annotations[9])
      });
    });

    graph.forEachEdge((key, attributes, source, target) => {
      const distance = numberOrNull(attributes.dist);

      if (
        distance === null ||
        !Number.isInteger(distance) ||
        distance < 0 ||
        distance > 269
      ) {
        throw new Error(
          'Invalid PLING DCJ distance in displayed graph.'
        );
      }

      edges.push({
        source,
        target,
        dcj_distance: distance
      });
    });

    const nodeSet = new Set(nodes.map(node => node.accession));

    if (nodeSet.size !== nodes.length) {
      throw new Error('Duplicate plasmid accessions in export.');
    }

    for (const edge of edges) {
      if (
        !nodeSet.has(edge.source) ||
        !nodeSet.has(edge.target)
      ) {
        throw new Error(
          'Export edge refers to a plasmid outside the selection.'
        );
      }
    }

    return {
      schema_version: 1,

      metadata: {
        application: 'PlasmidSurfer',
        dataset: 'PLSDB_2024_05_31_v2',
        export_scope: 'currently_displayed_neighborhood',
        relationship_source: 'PLING',
        relationship_metric: 'DCJ distance',
        network_type: 'undirected',
        focal_accession: state.nodes[state.focused][0],
        max_display_distance: options().maxDistance,
        displayed_neighbor_limit: options().limit,

        original_pling_relationships:
          state.summary.total_pling_relationships,

        reduced_visualization_relationships:
          state.summary.visualization_edges,

        exported_nodes: nodes.length,
        exported_edges: edges.length,

        scientific_notes: [
          'Exports contain only currently displayed reduced-network edges.',
          'They do not contain all original PLING relationships.',
          'Connected components are not official PLING community assignments.',
          'AMRFinderPlus counts represent annotation records, not unique genes.',
          'Missing annotation counts remain null, not zero.',
          'Sequence-similarity search hits are not PLING edges.'
        ]
      },

      nodes,
      edges
    };
  }

  window.PlasmidSurferFullNetwork = Object.freeze({
    resolveAccession,
    openAccession,
    snapshotNeighborhood
  });

  load();
})();
