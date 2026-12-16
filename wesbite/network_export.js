'use strict';

/*
 * PlasmidSurfer scientific network exports.
 *
 * Exports the currently displayed PLING neighborhood.
 * Does not invent edges or export component overview bubbles as plasmids.
 */

(() => {
  const network = window.PlasmidSurferFullNetwork;

  if (!network || typeof network.snapshotNeighborhood !== 'function') {
    console.error('PlasmidSurfer neighborhood export API unavailable.');
    return;
  }

  const NODE_FIELDS = [
    ['accession', 'string'],
    ['species', 'string'],
    ['length_bp', 'integer'],
    ['source_pling_relationship_count', 'integer'],
    ['connected_component_id', 'integer'],
    ['is_focal_plasmid', 'boolean'],
    ['predicted_mobility', 'string'],
    ['replicons', 'string'],
    ['relaxase_types', 'string'],
    ['mpf_type', 'string'],
    ['orit_types', 'string'],
    ['amrfinder_record_count', 'integer'],
    ['integron_element_count', 'integer'],
    ['isescan_feature_count', 'integer'],
    ['ta_distinct_loci', 'integer']
  ];

  const EDGE_FIELDS = [
    ['source', 'string'],
    ['target', 'string'],
    ['dcj_distance', 'integer']
  ];

  const button = document.createElement('button');
  button.id = 'ne-open';
  button.type = 'button';
  button.textContent = 'Export network';
  document.body.appendChild(button);

  const overlay = document.createElement('div');
  overlay.id = 'ne-overlay';
  overlay.hidden = true;

  overlay.innerHTML = `
    <section class="ne-dialog"
             role="dialog"
             aria-modal="true"
             aria-labelledby="ne-title">

      <header class="ne-header">
        <h2 id="ne-title">Export PLING network</h2>
        <button id="ne-close" type="button"
                aria-label="Close">✕</button>
      </header>

      <p>
        Export the <strong>currently displayed plasmid
        neighborhood</strong>, including scientific node attributes
        and PLING DCJ distances.
      </p>

      <p class="ne-notice">
        This is a reduced visualization network, not the complete
        14,440,468-relationship PLING dataset.
        Connected components are not official PLING communities.
      </p>

      <label for="ne-format">Export format</label>

      <select id="ne-format">
        <option value="graphml">GraphML</option>
        <option value="gexf">GEXF</option>
        <option value="json">JSON</option>
        <option value="nodes_csv">Nodes CSV</option>
        <option value="edges_csv">Edges CSV</option>
        <option value="metadata_json">Metadata JSON</option>
      </select>

      <div class="ne-actions">
        <button id="ne-download" type="button">
          Download
        </button>
      </div>

      <p id="ne-status" role="status" aria-live="polite"></p>

      <p class="ne-note">
        Select a plasmid in the network before exporting.
        Node annotation counts represent records or loci,
        not necessarily unique genes or experimentally
        validated biological functions.
      </p>
    </section>
  `;

  document.body.appendChild(overlay);

  const $ = id => overlay.querySelector('#' + id);

  function close() {
    overlay.hidden = true;
    button.focus();
  }

  button.addEventListener('click', () => {
    overlay.hidden = false;
    $('ne-status').textContent = '';
    $('ne-format').focus();
  });

  $('ne-close').addEventListener('click', close);

  overlay.addEventListener('click', event => {
    if (event.target === overlay) close();
  });

  document.addEventListener('keydown', event => {
    if (event.key === 'Escape' && !overlay.hidden) close();
  });

  function xml(value) {
    return String(value ?? '')
      .replace(/[\u0000-\u0008\u000B\u000C\u000E-\u001F\uFFFE\uFFFF]/g, '')
      .replace(/&/g, '&amp;')
      .replace(/</g, '&lt;')
      .replace(/>/g, '&gt;')
      .replace(/"/g, '&quot;')
      .replace(/'/g, '&apos;');
  }

  function csvCell(value) {
    if (value === null || value === undefined) return '';

    let text = typeof value === 'string'
      ? value : String(value);

    // Prevent spreadsheet software interpreting text as formulas.
    if (typeof value === 'string' &&
        /^[\s]*[=+@-]/.test(text)) {
      text = "'" + text;
    }

    return '"' + text.replace(/"/g, '""') + '"';
  }

  function makeCSV(rows, fields) {
    const names = fields.map(field => field[0]);

    const lines = [
      names.map(csvCell).join(',')
    ];

    for (const row of rows) {
      lines.push(
        names.map(name => csvCell(row[name])).join(',')
      );
    }

    return lines.join('\r\n') + '\r\n';
  }

  function graphML(data) {
    const result = [
      '<?xml version="1.0" encoding="UTF-8"?>',
      '<graphml xmlns="http://graphml.graphdrawing.org/xmlns">',
      '<key id="g_provenance" for="graph" ' +
        'attr.name="provenance_json" attr.type="string"/>'
    ];

    for (const [name, type] of NODE_FIELDS) {
      const graphType = type === 'integer' ? 'int' : type;

      result.push(
        `<key id="n_${xml(name)}" for="node" ` +
        `attr.name="${xml(name)}" attr.type="${graphType}"/>`
      );
    }

    result.push(
      '<key id="e_dcj_distance" for="edge" ' +
      'attr.name="dcj_distance" attr.type="int"/>'
    );

    result.push('<graph id="PLING" edgedefault="undirected">');

    result.push(
      `<data key="g_provenance">${xml(
        JSON.stringify(data.metadata)
      )}</data>`
    );

    for (const node of data.nodes) {
      result.push(`<node id="${xml(node.accession)}">`);

      for (const [name] of NODE_FIELDS) {
        const value = node[name];

        if (value === null || value === undefined) continue;

        result.push(
          `<data key="n_${xml(name)}">${xml(value)}</data>`
        );
      }

      result.push('</node>');
    }

    data.edges.forEach((edge, index) => {
      result.push(
        `<edge id="e${index + 1}" ` +
        `source="${xml(edge.source)}" ` +
        `target="${xml(edge.target)}">` +
        `<data key="e_dcj_distance">` +
        `${xml(edge.dcj_distance)}</data></edge>`
      );
    });

    result.push('</graph>', '</graphml>');

    return result.join('\n') + '\n';
  }

  function gexf(data) {
    const result = [
      '<?xml version="1.0" encoding="UTF-8"?>',
      '<gexf xmlns="http://www.gexf.net/1.2draft" version="1.2">',
      `<meta lastmodifieddate="${new Date().toISOString().slice(0, 10)}">`,
      '<creator>PlasmidSurfer</creator>',
      `<description>${xml(JSON.stringify(data.metadata))}</description>`,
      '</meta>',
      '<graph mode="static" defaultedgetype="undirected">',
      '<attributes class="node">'
    ];

    NODE_FIELDS.forEach(([name, type], index) => {
      result.push(
        `<attribute id="${index}" ` +
        `title="${xml(name)}" type="${type}"/>`
      );
    });

    result.push('</attributes>');
    result.push('<attributes class="edge">');
    result.push(
      '<attribute id="0" title="dcj_distance" type="integer"/>'
    );
    result.push('</attributes>');

    result.push('<nodes>');

    for (const node of data.nodes) {
      result.push(
        `<node id="${xml(node.accession)}" ` +
        `label="${xml(node.accession)}">`
      );

      result.push('<attvalues>');

      NODE_FIELDS.forEach(([name], index) => {
        const value = node[name];

        if (value === null || value === undefined) return;

        result.push(
          `<attvalue for="${index}" value="${xml(value)}"/>`
        );
      });

      result.push('</attvalues>', '</node>');
    }

    result.push('</nodes>', '<edges>');

    data.edges.forEach((edge, index) => {
      result.push(
        `<edge id="${index + 1}" ` +
        `source="${xml(edge.source)}" ` +
        `target="${xml(edge.target)}">`,
        '<attvalues>',
        `<attvalue for="0" value="${xml(edge.dcj_distance)}"/>`,
        '</attvalues>',
        '</edge>'
      );
    });

    result.push('</edges>', '</graph>', '</gexf>');

    return result.join('\n') + '\n';
  }

  function download(filename, content, mimeType) {
    const blob = new Blob([content], {
      type: mimeType + ';charset=utf-8'
    });

    const url = URL.createObjectURL(blob);
    const link = document.createElement('a');

    link.href = url;
    link.download = filename;

    document.body.appendChild(link);
    link.click();
    link.remove();

    setTimeout(() => URL.revokeObjectURL(url), 30000);
  }

  $('ne-download').addEventListener('click', () => {
    const status = $('ne-status');

    try {
      const data = network.snapshotNeighborhood();
      const format = $('ne-format').value;

      const name = String(data.metadata.focal_accession)
        .replace(/[^A-Za-z0-9._-]/g, '_');

      const prefix = 'PlasmidSurfer_PLING_' + name;

      let content;
      let extension;
      let mime;

      switch (format) {
        case 'graphml':
          content = graphML(data);
          extension = 'graphml';
          mime = 'application/xml';
          break;

        case 'gexf':
          content = gexf(data);
          extension = 'gexf';
          mime = 'application/xml';
          break;

        case 'json':
          content = JSON.stringify(data, null, 2) + '\n';
          extension = 'json';
          mime = 'application/json';
          break;

        case 'nodes_csv':
          content = makeCSV(data.nodes, NODE_FIELDS);
          extension = 'nodes.csv';
          mime = 'text/csv';
          break;

        case 'edges_csv':
          content = makeCSV(data.edges, EDGE_FIELDS);
          extension = 'edges.csv';
          mime = 'text/csv';
          break;

        case 'metadata_json':
          content = JSON.stringify(data.metadata, null, 2) + '\n';
          extension = 'metadata.json';
          mime = 'application/json';
          break;

        default:
          throw new Error('Unsupported export format.');
      }

      download(`${prefix}.${extension}`, content, mime);

      status.className = '';
      status.textContent =
        `Download requested: ${data.nodes.length} plasmids, ` +
        `${data.edges.length} PLING edges.`;

    } catch (error) {
      status.className = 'ne-error';
      status.textContent = error.message;
    }
  });

  window.PlasmidSurferNetworkExportFormats = Object.freeze({
    graphML,
    gexf,
    makeCSV
  });
})();
