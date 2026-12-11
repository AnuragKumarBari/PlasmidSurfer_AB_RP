#!/usr/bin/env python3
"""Idempotently integrate the experimental annotation detail UI into catalog.html.

This changes only the catalog page. No graph, risk scoring, or analysis inputs
are altered. Inspect `git diff` before committing.
"""
from pathlib import Path


CSS = '<link rel="stylesheet" href="annotation_explorer.css">'
JS = '<script src="annotation_explorer.js" defer></script>'
CALL = '    window.PlasmidAnnotationExplorer.load(row[0]);'
ANCHOR = "    $('details').scrollIntoView({behavior:'smooth',block:'nearest'});"


def install(path: Path) -> bool:
    html = path.read_text(encoding='utf-8')
    installed = [CSS in html, JS in html, CALL in html]
    if all(installed):
        return False
    if any(installed):
        raise ValueError('Partial UI integration found; inspect catalog.html before retrying')
    if html.count(ANCHOR) != 1 or html.count('</head>') != 1 or html.count('</body>') != 1:
        raise ValueError('Unexpected catalog.html structure: no changes made')
    html = html.replace('</head>', f'  {CSS}\n</head>', 1)
    html = html.replace(ANCHOR, ANCHOR + '\n' + CALL, 1)
    html = html.replace('</body>', f'{JS}\n</body>', 1)
    path.write_text(html, encoding='utf-8')
    return True


def ignore_generated_shards(path: Path) -> bool:
    """Keep the 173.51 MiB generated dataset out of routine git staging."""
    rule = '/wesbite/annotations/v1/'
    content = path.read_text(encoding='utf-8') if path.exists() else ''
    if rule in content.splitlines():
        return False
    suffix = '' if not content or content.endswith('\n') else '\n'
    content += suffix + '# Locally generated annotation shards; publish separately after review.\n' + rule + '\n'
    path.write_text(content, encoding='utf-8')
    return True


def main():
    target = Path('wesbite/catalog.html')
    for asset in ('wesbite/annotation_explorer.js', 'wesbite/annotation_explorer.css'):
        if not Path(asset).is_file():
            raise SystemExit(f'Missing expected frontend file: {asset}')
    try:
        changed = install(target)
    except (OSError, ValueError) as error:
        raise SystemExit(str(error)) from error
    ignored = ignore_generated_shards(Path('.gitignore'))
    print('Annotation explorer catalog integration:', 'UPDATED' if changed else 'ALREADY INSTALLED')
    print('Generated 173.51 MiB shards ignored by git:', 'ADDED' if ignored else 'ALREADY PROTECTED')
    print('Next: git diff --check && git diff -- wesbite/catalog.html .gitignore')


if __name__ == '__main__':
    main()
