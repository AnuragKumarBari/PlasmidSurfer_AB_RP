'use strict';

/*
 * PlasmidSurfer FASTA sequence-search interface.
 * Uses the existing PLSDB API proxy and full-network navigation bridge.
 * FASTA content is not persisted by this frontend.
 */
(() => {
  const API = '/api/plsdb';
  const MAX_BYTES = 25 * 1024 * 1024;
  const MAX_POLL_MS = 10 * 60 * 1000;
  const sleep = ms => new Promise(resolve => setTimeout(resolve, ms));

  const openButton = document.createElement('button');
  openButton.id = 'fs-open';
  openButton.type = 'button';
  openButton.textContent = '🧬 Search by FASTA';
  document.body.appendChild(openButton);

  const dialog = document.createElement('div');
  dialog.id = 'fs-overlay';
  dialog.hidden = true;

  dialog.innerHTML = `
    <section class="fs-dialog" role="dialog" aria-modal="true"
             aria-labelledby="fs-title">
      <header class="fs-header">
        <div>
          <h2 id="fs-title">Search PLSDB by sequence</h2>
          <p>Find similar plasmids and explore matches in the full network.</p>
        </div>
        <button id="fs-close" type="button" aria-label="Close">✕</button>
      </header>

      <p class="fs-notice">
        Submitted sequences are sent to the external PLSDB search service.
        Do not upload unpublished, confidential, or sensitive sequences
        unless you are authorised to share them.
      </p>

      <div class="fs-form">
        <label>
          Upload FASTA
          <input id="fs-file" type="file" accept=".fa,.fasta,.fna,.txt">
        </label>

        <label>
          Or paste FASTA
          <textarea id="fs-paste" rows="5"
                    placeholder=">my_plasmid&#10;ATGCGT..."></textarea>
        </label>

        <div class="fs-options">
          <label>
            Search method
            <select id="fs-method">
              <option value="mash_dist">Mash dist — whole plasmid</option>
              <option value="mash_screen">Mash screen — containment</option>
              <option value="blastn">BLASTn — genes and fragments</option>
            </select>
          </label>

          <label>
            Minimum identity (%; BLASTn)
            <input id="fs-identity" type="number" min="0" max="100"
                   value="70">
          </label>

          <label>
            Minimum query coverage (%; BLASTn)
            <input id="fs-coverage" type="number" min="0" max="100"
                   value="70">
          </label>

          <label>
            Display hits
            <select id="fs-limit">
              <option value="20">20</option>
              <option value="50" selected>50</option>
              <option value="100">100</option>
              <option value="200">200</option>
            </select>
          </label>
        </div>

        <div class="fs-options">
          <label class="fs-check">
            <input id="fs-winner" type="checkbox">
            Mash screen: winner-takes-all
          </label>
          <label class="fs-check">
            <input id="fs-individual" type="checkbox">
            Mash dist: sketch records individually
          </label>
        </div>

        <div class="fs-actions">
          <button id="fs-submit" type="button">Run PLSDB search</button>
          <button id="fs-cancel" type="button" disabled>Cancel</button>
          <button id="fs-refresh" type="button" hidden>
            Refresh network matching
          </button>
        </div>
      </div>

      <p id="fs-status" role="status" aria-live="polite"></p>
      <p id="fs-summary"></p>
      <div id="fs-results" class="fs-results"></div>

      <p class="fs-footnote">
        Mash/BLASTn results describe sequence similarity.
        PLING/DCJ network edges are a separate analysis.
        Network accessions originate from PLSDB 2024_05_31_v2.
      </p>
    </section>
  `;

  document.body.appendChild(dialog);

  const $ = id => dialog.querySelector('#' + id);
  const status = (message, isError = false) => {
    $('fs-status').textContent = message;
    $('fs-status').className = isError ? 'fs-error' : '';
  };

  let controller = null;
  let cancelled = false;
  let lastRows = [];
  let lastMethod = '';

  function close() {
    if (controller) {
      cancelled = true;
      controller.abort();
    }
    dialog.hidden = true;
    openButton.focus();
  }

  openButton.onclick = () => {
    dialog.hidden = false;
    $('fs-file').focus();
  };

  $('fs-close').onclick = close;
  dialog.addEventListener('click', event => {
    if (event.target === dialog) close();
  });

  document.addEventListener('keydown', event => {
    if (event.key === 'Escape' && !dialog.hidden) close();
  });

  $('fs-cancel').onclick = () => {
    cancelled = true;
    if (controller) controller.abort();
    status('Search cancelled.');
  };

  function parseFasta(text, method) {
    const records = [];
    let current = null;

    for (const rawLine of text.split(/\r?\n/)) {
      const line = rawLine.trim();
      if (!line) continue;

      if (line.startsWith('>')) {
        const name = line.slice(1).trim();
        if (!name) throw new Error('FASTA header cannot be empty.');
        current = { name, sequence: '' };
        records.push(current);
      } else {
        if (!current) {
          throw new Error('FASTA must begin with a >header.');
        }
        const sequence = line.replace(/\s+/g, '').toUpperCase();
        if (!/^[ACGTRYSWKMBDHVN]+$/.test(sequence)) {
          throw new Error(
            `Invalid nucleotide characters in FASTA record: ${current.name}`
          );
        }
        current.sequence += sequence;
      }
    }

    if (!records.length || records.some(r => !r.sequence)) {
      throw new Error('FASTA contains no complete sequence records.');
    }

    if (method === 'blastn') {
      if (records.length > 10) {
        throw new Error('BLASTn accepts at most 10 FASTA records.');
      }
      const invalid = records.find(
        r => r.sequence.length < 100 || r.sequence.length > 5000
      );
      if (invalid) {
        throw new Error(
          'BLASTn requires 100–5,000 bp per record. ' +
          `Invalid record: ${invalid.name} (${invalid.sequence.length} bp).`
        );
      }
    }

    return records;
  }

  async function request(url, options = {}) {
    controller = new AbortController();
    const timeout = setTimeout(() => controller.abort(), 58000);

    try {
      const response = await fetch(url, {
        ...options,
        signal: controller.signal
      });

      const text = await response.text();

      let data;
      try {
        data = JSON.parse(text);
      } catch {
        throw new Error(
          `PLSDB returned an invalid response (HTTP ${response.status}).`
        );
      }

      if (!response.ok) {
        throw new Error(data.error || `HTTP ${response.status}`);
      }

      if (String(data.label || '').toLowerCase() === 'error') {
        throw new Error(data.msg || data.message ||
          'PLSDB returned an application-level error.');
      }

      return data;
    } finally {
      clearTimeout(timeout);
      controller = null;
    }
  }

  function extractRows(data) {
    let result = data.results;

    if (typeof result === 'string') {
      result = JSON.parse(result);
    }

    if (Array.isArray(result)) return result;
    if (result && Array.isArray(result.result)) return result.result;
    if (result && Array.isArray(result.results)) return result.results;

    if (result && Array.isArray(result.columns) &&
        Array.isArray(result.data)) {
      return result.data.map(values =>
        Object.fromEntries(
          result.columns.map((column, i) => [column, values[i]])
        )
      );
    }

    throw new Error('Unrecognised PLSDB result-table format.');
  }

  function accession(row) {
    return String(
      row.NUCCORE_ACC || row.ACCESSION || row.accession ||
      row.sseqid || row.subject_accession || ''
    ).trim();
  }

  function textCell(tr, value) {
    const td = document.createElement('td');
    td.textContent = value === null || value === undefined ||
      value === '' ? '—' : String(value);
    tr.appendChild(td);
    return td;
  }

  function numeric(value, digits = 2) {
    if (value === '' || value === null || value === undefined) {
      return '—';
    }
    const number = Number(value);
    return Number.isFinite(number) ? number.toFixed(digits) : String(value);
  }

  function renderResults() {
    const container = $('fs-results');
    container.replaceChildren();

    const network = window.PlasmidSurferFullNetwork;
    const valid = lastRows.filter(row => accession(row));
    const unique = new Set(valid.map(row => accession(row)));

    const total = valid.length;
    const maximum = Number($('fs-limit').value);
    const shown = valid.slice(0, maximum);

    let exact = 0;
    let version = 0;
    let missing = 0;

    for (const acc of unique) {
      const match = network?.resolveAccession(acc);

      if (match?.status === 'matched') {
        if (match.match_type === 'exact') exact++;
        else version++;
      } else if (match?.status === 'not_in_network') {
        missing++;
      }
    }

    $('fs-summary').textContent =
      `${total.toLocaleString()} alignment records; ` +
      `${unique.size.toLocaleString()} distinct reported accessions. ` +
      `Network: ${exact} exact, ${version} different-version, ` +
      `${missing} absent. Showing ${shown.length}.`;

    if (!shown.length) {
      status('Search completed, but no accession-bearing hits were returned.');
      return;
    }

    const wrap = document.createElement('div');
    wrap.className = 'fs-table-wrap';

    const table = document.createElement('table');
    const head = document.createElement('thead');
    const row = document.createElement('tr');

    const headers = lastMethod === 'blastn'
      ? ['#', 'Query', 'PLSDB accession', 'Identity %',
         'Query coverage %', 'Bit score', 'E-value',
         'Network match', 'Explore']
      : ['#', 'Query', 'PLSDB accession',
         lastMethod === 'mash_dist' ? 'Mash distance' : 'Reported identity',
         'Shared hashes', 'P-value',
         'Network match', 'Explore'];

    for (const header of headers) {
      const th = document.createElement('th');
      th.textContent = header;
      row.appendChild(th);
    }
    head.appendChild(row);
    table.appendChild(head);

    const body = document.createElement('tbody');

    shown.forEach((hit, index) => {
      const tr = document.createElement('tr');
      const acc = accession(hit);
      const match = network?.resolveAccession(acc);

      textCell(tr, index + 1);
      textCell(tr, hit.qseqid || hit.query_id || '—');
      textCell(tr, acc);

      if (lastMethod === 'blastn') {
        textCell(tr, numeric(hit.pident ?? hit.identity));
        textCell(tr, numeric(
          hit.qcovhsp ?? hit.qcov ?? hit.qcovs ?? hit.query_cover
        ));
        textCell(tr, numeric(hit.bitscore ?? hit.bit_score));
        textCell(tr, hit.evalue ?? '—');
      } else {
        textCell(tr, lastMethod === 'mash_dist'
          ? numeric(hit.distance ?? hit.mash_dist, 5)
          : numeric(hit.identity, 5));
        textCell(tr, hit.shared_hashes ?? hit['shared-hashes'] ?? '—');
        textCell(tr, hit.pvalue ?? hit.p_value ?? '—');
      }

      const matchLabel = match?.status === 'matched'
        ? match.match_type === 'exact'
          ? 'Exact accession'
          : `Different version: ${match.accession}`
        : match?.status === 'ambiguous_version'
          ? 'Ambiguous versions'
          : match?.status === 'loading'
            ? 'Network loading'
            : 'Not in network';

      textCell(tr, matchLabel);

      const action = textCell(tr, '');
      const button = document.createElement('button');
      button.type = 'button';
      button.textContent = 'Explore';

      button.disabled = match?.status !== 'matched';

      button.onclick = () => {
        const result = network.openAccession(acc);
        if (result.status === 'matched') close();
        else status(`Cannot open ${acc}: ${result.status}`, true);
      };

      action.appendChild(button);
      body.appendChild(tr);
    });

    table.appendChild(body);
    wrap.appendChild(table);
    container.appendChild(wrap);

    $('fs-refresh').hidden = false;
    status('PLSDB search completed. Select Explore to open a matching plasmid.');
  }

  $('fs-refresh').onclick = renderResults;
  $('fs-limit').onchange = () => {
    if (lastRows.length) renderResults();
  };

  $('fs-submit').onclick = async () => {
    $('fs-submit').disabled = true;
    $('fs-cancel').disabled = false;
    $('fs-refresh').hidden = true;
    $('fs-results').replaceChildren();
    $('fs-summary').textContent = '';
    cancelled = false;
    lastRows = [];

    try {
      const method = $('fs-method').value;
      const file = $('fs-file').files[0];
      const pasted = $('fs-paste').value.trim();

      if (!pasted && !file) {
        throw new Error('Upload or paste a FASTA sequence first.');
      }

      if (file && file.size > MAX_BYTES) {
        throw new Error('FASTA exceeds the 25 MiB upload limit.');
      }

      const fasta = pasted || await file.text();

      if (new Blob([fasta]).size > MAX_BYTES) {
        throw new Error('FASTA exceeds the 25 MiB upload limit.');
      }

      const records = parseFasta(fasta, method);

      const identity = Number($('fs-identity').value);
      const coverage = Number($('fs-coverage').value);

      if (![identity, coverage].every(
        value => Number.isFinite(value) && value >= 0 && value <= 100
      )) {
        throw new Error('Identity and coverage must be between 0 and 100.');
      }

      const form = new FormData();
      form.append('fasta_file',
        new Blob([fasta], { type: 'text/plain' }), 'query.fasta');
      form.append('search_type', method);
      form.append('mash_max_v', '1');
      form.append('mash_max_d', '1');
      form.append('mash_min_i', '0');
      form.append('mash_screen_w',
        method === 'mash_screen' && $('fs-winner').checked ? 'true' : 'false');
      form.append('mash_dist_i',
        method === 'mash_dist' && $('fs-individual').checked ? 'true' : 'false');
      form.append('blastn_min_i', String(identity));
      form.append('blastn_min_c', String(coverage));
      form.append('tblastn_min_c', '90');

      const totalBp = records.reduce((sum, record) =>
        sum + record.sequence.length, 0);

      status(`Submitting ${records.length} FASTA record(s), ` +
        `${totalBp.toLocaleString()} bp...`);

      let data = await request(API, { method: 'POST', body: form });

      const jobId = data.job_id;

      if (!jobId && String(data.label).toLowerCase() !== 'finished') {
        throw new Error('PLSDB did not provide a job ID.');
      }

      const start = Date.now();

      while (String(data.label).toLowerCase() !== 'finished') {
        if (cancelled) throw new Error('Search cancelled.');

        if (Date.now() - start > MAX_POLL_MS) {
          throw new Error('PLSDB search exceeded the 10-minute polling limit.');
        }

        const label = String(data.label || data.status || '').toLowerCase();

        if (!['started', 'pending', 'queued', 'running',
               'processing'].includes(label)) {
          throw new Error(`Unexpected PLSDB job status: ${label}`);
        }

        status(`PLSDB ${method} job ${jobId}: ${label}...`);

        await sleep(3000);

        if (cancelled) throw new Error('Search cancelled.');

        data = await request(
          `${API}?job_id=${encodeURIComponent(jobId)}`,
          { headers: { Accept: 'application/json' } }
        );
      }

      if (cancelled) throw new Error('Search cancelled.');

      lastRows = extractRows(data);
      lastMethod = method;
      renderResults();

    } catch (error) {
      status(
        cancelled ? 'Search cancelled.' :
          `PLSDB search failed: ${error.message}`,
        !cancelled
      );
    } finally {
      $('fs-submit').disabled = false;
      $('fs-cancel').disabled = true;
    }
  };
})();
