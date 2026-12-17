'use strict';

/*
 * PlasmidSurfer full reduced-network scientific downloads.
 *
 * The downloadable files are generated and validated separately.
 * This module only exposes those static files to researchers.
 */

(() => {
  const overlay = document.getElementById('ne-overlay');

  if (!overlay) {
    console.error('Network export window was not found.');
    return;
  }

  const dialog = overlay.querySelector('.ne-dialog');

  if (!dialog || document.getElementById('ne-full-downloads')) {
    return;
  }

  const BASE = 'full_network/v1/downloads/';
  const PREFIX = 'PlasmidSurfer_FullReduced_72556';

  const files = [
    {
      filename: `${PREFIX}_nodes.csv.gz`,
      label: 'Nodes CSV',
      description: '72,556 plasmids with scientific annotations',
      size: '1.11 MiB'
    },
    {
      filename: `${PREFIX}_edges.csv.gz`,
      label: 'Edges CSV',
      description: '277,086 PLING edges with DCJ distances',
      size: '1.25 MiB'
    },
    {
      filename: `${PREFIX}_network.json.gz`,
      label: 'Complete network JSON',
      description: 'Nodes, edges and provenance in one file',
      size: '2.78 MiB'
    },
    {
      filename: `${PREFIX}.graphml.gz`,
      label: 'GraphML',
      description: 'NetworkX, Cytoscape and other graph tools',
      size: '4.60 MiB'
    },
    {
      filename: `${PREFIX}.gexf.gz`,
      label: 'GEXF',
      description: 'Gephi-compatible graph exchange format',
      size: '4.81 MiB'
    },
    {
      filename: `${PREFIX}_metadata.json`,
      label: 'Scientific metadata',
      description: 'Dataset provenance and interpretation notes',
      size: 'JSON'
    }
  ];

  const section = document.createElement('section');
  section.id = 'ne-full-downloads';

  const title = document.createElement('h3');
  title.textContent = 'Download the complete reduced network';

  const description = document.createElement('p');
  description.textContent =
    'Download all 72,556 plasmids and 277,086 retained PLING ' +
    'visualization edges. These files include scientific annotations, ' +
    'DCJ distances and dataset provenance.';

  const summary = document.createElement('div');
  summary.className = 'ne-full-summary';

  summary.textContent =
    'Dataset: PLSDB 2024_05_31_v2 | ' +
    'Plasmids: 72,556 | ' +
    'Reduced edges: 277,086';

  const list = document.createElement('div');
  list.className = 'ne-download-list';

  for (const file of files) {
    const row = document.createElement('div');
    row.className = 'ne-download-row';

    const information = document.createElement('div');
    information.className = 'ne-download-information';

    const label = document.createElement('strong');
    label.textContent = file.label;

    const details = document.createElement('small');
    details.textContent = file.description;

    information.append(label, details);

    const link = document.createElement('a');

    link.href = BASE + encodeURIComponent(file.filename);
    link.download = file.filename;
    link.className = 'ne-download-link';
    link.textContent = 'Download';

    link.setAttribute(
      'aria-label',
      `Download ${file.label}, ${file.size}`
    );

    row.append(information, link);
    list.appendChild(row);
  }

  const checksums = document.createElement('p');
  checksums.className = 'ne-download-checksums';

  checksums.append(
    document.createTextNode(
      'Verify downloaded files using the '
    )
  );

  const checksumLink = document.createElement('a');
  checksumLink.href = BASE + 'SHA256SUMS.txt';
  checksumLink.download = 'SHA256SUMS.txt';
  checksumLink.textContent = 'SHA-256 checksum manifest';

  checksums.append(checksumLink);
  checksums.append(
    document.createTextNode('.')
  );

  const caution = document.createElement('p');
  caution.className = 'ne-full-caution';

  caution.textContent =
    'Scientific scope: These files contain the complete reduced ' +
    'visualization network, not all 14,440,468 original PLING ' +
    'relationships. Connected components are not official PLING ' +
    'community assignments. Missing annotation values are ' +
    'distinguished from confirmed zero counts.';

  const instruction = document.createElement('p');
  instruction.className = 'ne-download-instruction';

  instruction.textContent =
    'GraphML, GEXF, CSV and JSON files are gzip-compressed. ' +
    'Decompress them before importing into software that does ' +
    'not accept .gz files directly.';

  section.append(
    title,
    description,
    summary,
    list,
    checksums,
    caution,
    instruction
  );

  const finalNote = dialog.querySelector('.ne-note');

  if (finalNote) {
    dialog.insertBefore(section, finalNote);
  } else {
    dialog.appendChild(section);
  }

  console.info(
    'PlasmidSurfer: six full-network download links available.'
  );
})();
