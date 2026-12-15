/* PlasmidSurfer full-PLSDB network explorer. Graph-derived components are not PLING types. */
(() => {
  'use strict';

  const $ = id => document.getElementById(id);
  const fmt = n => Number(n).toLocaleString('en-US');
  const escapeHTML = value => String(value ?? '').replace(/[&<>"']/g,
    ch => ({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[ch]));
  const status = text => { $('status').textContent = text; };
  const state = {nodes:[], edges:[], summary:null, lookup:new Map(), components:[],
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

  function showOverview() {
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
      x:0, y:0, size:15, color:'#e36428', label:center[0],
      kind:'plasmid', index, zIndex:3, forceLabel:true
    });
    selected.forEach((neighbor, j) => {
      const node = state.nodes[neighbor.index];
      const angle = (j+1) * 2.399963229728653;
      const radius = 20 + 8 * Math.sqrt(neighbor.distance+1) + 4*Math.sqrt(j+1);
      graph.addNode(node[0], {
        x:radius*Math.cos(angle), y:radius*Math.sin(angle),
        size:3+Math.min(4,Math.log2(1+Number(node[3]))*0.45),
        color:node[1] === center[1] ? '#1768bc' : '#149e8e',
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
    const hasSourceEdges = Number(center[3]) > 0;
    $('details').innerHTML =
      `<strong>Accession:</strong> ${escapeHTML(center[0])}<br>` +
      `<strong>Species:</strong> ${escapeHTML(String(center[1] || 'Unknown').replace(/_/g,' '))}<br>` +
      `<strong>Length:</strong> ${escapeHTML(center[2] || 'Unknown')} bp<br>` +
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
      const [nodes,edges,summary] = await Promise.all([
        getJSON('full_network/v1/nodes.json.gz'),
        getJSON('full_network/v1/edges.json.gz'),
        getJSON('full_network/v1/summary.json')
      ]);
      state.nodes=nodes; state.edges=edges; state.summary=summary;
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
  load();
})();
