/* PlasmidSurfer experimental detail explorer: one hash shard loaded on demand.
 * No backend, no original graph/risk score modification, no bulk feature preload.
 */
'use strict';
(() => {
  const host = document.getElementById('network-annotations') || document.getElementById('details');
  if (!host) return;

  const root = document.createElement('div');
  root.id = 'annotation-explorer';
  root.hidden = true;
  host.appendChild(root);

  const layers = [
    ['amrfinder', 'AMRFinderPlus', ['Element symbol', 'Element name', 'Start', 'Stop', 'Strand', 'Class', 'Subclass', '% Identity to reference', '% Coverage of reference', 'Method']],
    ['mobtyper', 'MOB-typer', ['predicted_mobility', 'rep_type(s)', 'relaxase_type(s)', 'mpf_type', 'orit_type(s)', 'primary_cluster_id', 'secondary_cluster_id', 'predicted_host_range_overall_name']],
    ['integronfinder', 'IntegronFinder elements', ['ID_integron', 'type_elt', 'annotation', 'pos_beg', 'pos_end', 'strand', 'considered_topology']],
    ['isescan', 'ISEScan', ['family', 'cluster', 'isBegin', 'isEnd', 'isLen', 'strand', 'score', 'E-value']],
    ['ta', 'Type II toxin–antitoxin candidates', ['gene_1', 'gene_2', 'preferred_toxin', 'preferred_antitoxin', 'role_assignment_status', 'reference_support_class', 'reciprocal_role_assignment', 'competing_gene_partner', 'circular_neighbour', 'reconstructed_component']]
  ];
  const CHUNK = 50;
  const MAX_CACHED_SHARDS = 3;
  let manifestPromise = null;
  const cache = new Map();
  let selection = 0;

  function node(tag, value, className) {
    const el = document.createElement(tag);
    if (value !== undefined) el.textContent = String(value);
    if (className) el.className = className;
    return el;
  }
  function displayValue(value) {
    return value === null || value === undefined || value === '' ? 'Not reported' : String(value);
  }
  function setMessage(message, isError = false) {
    root.replaceChildren(node('p', message, isError ? 'annot-error' : 'annot-muted'));
    root.hidden = false;
  }
  async function fetchJSON(url) {
    const response = await fetch(url);
    if (!response.ok) throw new Error(`${url}: HTTP ${response.status}`);
    return response.json();
  }
  async function fetchGzipJSON(url) {
    const response = await fetch(url);
    if (!response.ok) {
      throw new Error(`${url}: HTTP ${response.status}`);
    }

    const buffer = await response.arrayBuffer();
    const bytes = new Uint8Array(buffer);

    let text;

    if (bytes[0] === 0x1f && bytes[1] === 0x8b) {
      if (typeof DecompressionStream !== 'function') {
        throw new Error('This browser does not support gzip decompression.');
      }

      const stream = new Blob([buffer])
        .stream()
        .pipeThrough(new DecompressionStream('gzip'));

      text = await new Response(stream).text();
    } else {
      // Some servers transparently decompress gzip HTTP responses.
      text = new TextDecoder().decode(bytes);
    }

    return JSON.parse(text);
  }

  function getManifest() {
    if (!manifestPromise) {
      manifestPromise = fetchJSON('./annotations/v1/manifest.json').then(data => {
        if (data.schema_version !== 1 || data.plasmid_count !== 72556 || !data.columns) {
          throw new Error('Unsupported annotation manifest');
        }
        return data;
      }).catch(error => { manifestPromise = null; throw error; });
    }
    return manifestPromise;
  }
  async function hashPrefix(accession) {
    if (!globalThis.crypto || !crypto.subtle) {
      throw new Error('SHA-256 is unavailable. Use localhost or HTTPS.');
    }
    const bytes = new TextEncoder().encode(accession);
    const digest = new Uint8Array(await crypto.subtle.digest('SHA-256', bytes));
    return digest[0].toString(16).padStart(2, '0');
  }
  async function getShard(prefix, manifest) {
    if (cache.has(prefix)) return cache.get(prefix);
    const data = manifest.shard_encoding === 'gzip'
      ? await fetchGzipJSON(`./annotations/v1/${prefix}.json.gz`)
      : await fetchJSON(`./annotations/v1/${prefix}.json`);
    if (data.schema_version !== 1 || data.shard !== prefix || !data.plasmids) {
      throw new Error(`Invalid annotation shard ${prefix}`);
    }
    cache.set(prefix, data);
    if (cache.size > MAX_CACHED_SHARDS) cache.delete(cache.keys().next().value);
    return data;
  }
  function renderTable(container, fields, records, preferred) {
    if (!Array.isArray(fields) || !Array.isArray(records)) throw new Error('Malformed feature table');
    const indices = preferred.filter(name => fields.includes(name)).map(name => fields.indexOf(name));
    if (!indices.length) throw new Error('No matching feature columns in annotation manifest');
    const wrapper = node('div', undefined, 'annot-table-wrap');
    const table = node('table', undefined, 'annot-table');
    const head = node('thead');
    const headings = node('tr');
    for (const index of indices) headings.append(node('th', fields[index]));
    head.append(headings);
    table.append(head);
    const body = node('tbody');
    table.append(body);
    wrapper.append(table);
    container.append(wrapper);
    container.append(node('p',
      'Scroll horizontally within the table to view additional annotation columns.',
      'annot-note'));

    let displayed = 0;
    const pager = node('button', undefined, 'annot-more');
    pager.type = 'button';
    function appendChunk() {
      for (const record of records.slice(displayed, displayed + CHUNK)) {
        if (!Array.isArray(record) || record.length !== fields.length) {
          throw new Error('Feature row does not match manifest columns');
        }
        const tr = node('tr');
        for (const index of indices) tr.append(node('td', displayValue(record[index])));
        body.append(tr);
      }
      displayed = Math.min(displayed + CHUNK, records.length);
      pager.textContent = `Show next ${Math.min(CHUNK, records.length - displayed)} of ${records.length - displayed} remaining records`;
      pager.hidden = displayed >= records.length;
    }
    pager.addEventListener('click', appendChunk);
    appendChunk();
    container.append(pager);
  }
  function renderLayer(parent, layer, title, preferred, entry, manifest) {
    const features = entry.features && entry.features[layer] || [];
    const count = entry.counts[layer];
    const status = entry.status[layer] || 'UNKNOWN';
    if (!Array.isArray(features)) throw new Error(`Invalid ${layer} features`);
    if (count === null && features.length) throw new Error(`Unresolved ${layer} has feature records`);
    if (count !== null && count !== features.length) throw new Error(`${layer} feature count mismatch`);

    const section = node('details', undefined, 'annot-layer');
    const countLabel = count === null ? 'unavailable' : count.toLocaleString('en-US');
    section.append(node('summary', `${title} · ${countLabel} records · ${status}`));
    const content = node('div', undefined, 'annot-content');
    if (count === null || status.toUpperCase() !== 'OK') {
      content.append(node('p', `Analysis status: ${status}. Missing or unresolved results must not be interpreted as absence.`, 'annot-caution'));
    } else if (count === 0) {
      content.append(node('p', 'No records detected by this completed computational analysis.', 'annot-muted'));
    } else {
      renderTable(content, manifest.columns[layer], features, preferred);
    }
    if (layer === 'amrfinder') content.append(node('p', 'Rows are annotation records; they do not necessarily represent distinct resistance genes.', 'annot-note'));
    if (layer === 'integronfinder') content.append(node('p', 'Rows describe integron-associated elements, not necessarily complete integrons.', 'annot-note'));
    if (layer === 'ta') content.append(node('p', 'Loci are predicted candidates. Homology to an experimental reference does not validate the locus experimentally. Ambiguous assignments are retained.', 'annot-note'));
    section.append(content);
    parent.append(section);
    return section;
  }
  function renderQC(parent, qc) {
    if (!qc || typeof qc !== 'object') return;
    const section = node('details', undefined, 'annot-layer');
    section.append(node('summary', 'Type II TA quality-control summary'));
    const list = node('dl', undefined, 'annot-qc');
    for (const [label, value] of Object.entries(qc)) {
      const field = node('div', undefined, 'annot-qc-field');
      field.append(
        node('dt', label.replaceAll('_', ' ')),
        node('dd', displayValue(value))
      );
      list.append(field);
    }
    section.append(list);
    parent.append(section);
  }
  function renderAnnotation(accession, entry, manifest) {
    root.replaceChildren();
    root.hidden = false;
    root.append(node('h3', `Detailed annotations · ${accession}`));
    root.append(node('p', 'Independent computational annotations from the PLSDB 2024_05_31_v2 cohort. Select a layer to inspect its features. Tables load in batches of 50 rows.', 'annot-muted'));
    const sections = node('div', undefined, 'annot-layers');
    root.append(sections);
    let firstPositive = null;
    for (const [layer, title, preferred] of layers) {
      const section = renderLayer(sections, layer, title, preferred, entry, manifest);
      if (!firstPositive && entry.counts[layer] > 0) firstPositive = section;
    }
    if (firstPositive) firstPositive.open = true;
    renderQC(sections, entry.ta_qc);
    root.append(node('p', 'Tool results describe in-silico predictions, not confirmed clinical resistance or transfer. Some tools can report multiple rows per biological locus.', 'annot-note'));
  }
  async function load(accession) {
    const request = ++selection;
    setMessage(`Loading detailed annotations for ${accession}…`);
    try {
      const [manifest, prefix] = await Promise.all([getManifest(), hashPrefix(accession)]);
      const shard = await getShard(prefix, manifest);
      if (request !== selection) return;
      const entry = shard.plasmids[accession];
      if (!entry || !entry.status || !entry.counts) throw new Error(`Accession ${accession} not found in annotation shard`);
      renderAnnotation(accession, entry, manifest);
    } catch (error) {
      if (request !== selection) return;
      setMessage(`Detailed annotations unavailable: ${error.message}. Confirm wesbite/annotations/v1 is present and the site is served from localhost or HTTPS.`, true);
    }
  }
  function clear() {
    ++selection;
    root.replaceChildren();
    root.hidden = true;
  }

  window.PlasmidAnnotationExplorer = {load, clear};
})();
