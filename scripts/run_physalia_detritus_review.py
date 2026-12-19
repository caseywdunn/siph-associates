#!/usr/bin/env python3
"""Run the reviewer-requested profile summary and bounded community sensitivity."""
import hashlib
import json
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    config = Path('config/physalia_detritus.json')
    settings = json.loads(config.read_text())
    inputs = [Path(settings[k]) for k in ('metadata','membership','original_tests','bacterial_grades','original_config')]
    sources = [config, Path(__file__), Path('scripts/analyze_physalia_detritus.py'), Path('scripts/export_physalia_detritus.py'),
               Path('workflow/scripts/analyze_physalia_detritus_sensitivity.R'),
               Path('docs/physalia_detritus_review_plan.md')]
    initial = {str(p): digest(p) for p in inputs + sources}
    commands = [[sys.executable, 'scripts/analyze_physalia_detritus.py'],
                [settings['rscript'], 'workflow/scripts/analyze_physalia_detritus_sensitivity.R', str(config)],
                [sys.executable, 'scripts/export_physalia_detritus.py']]
    for command in commands:
        subprocess.run(command, check=True)
    assert initial == {str(p): digest(p) for p in inputs + sources}
    out = Path(settings['output_dir'])
    outputs = {str(p): digest(p) for p in out.iterdir() if p.is_file() and p.name != 'provenance.json'}
    (out / 'provenance.json').write_text(json.dumps(dict(
        completed_utc=datetime.now(timezone.utc).isoformat(), commands=commands,
        git_revision=subprocess.check_output(['git','rev-parse','HEAD'],text=True).strip(),
        input_source_sha256=initial, output_sha256=outputs,
        settings=settings, checks=['inputs unchanged', 'current baseline reproduced before omission'],
        profile_provenance='profile_provenance.json',
    ), indent=2) + '\n')


if __name__ == '__main__':
    main()
