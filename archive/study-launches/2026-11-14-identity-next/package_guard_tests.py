"""Temporary manufactured packaging checks; never invoke live package()."""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path
import tempfile
import time


ARCHIVE = Path(__file__).resolve().parent


def main():
    path = ARCHIVE/'package.py'
    spec = importlib.util.spec_from_file_location('identity_next_package_guard', path)
    package = importlib.util.module_from_spec(spec); spec.loader.exec_module(package)
    started = time.perf_counter(); checks = []
    with tempfile.TemporaryDirectory(prefix='identity-next-package-guards-') as temporary:
        root = Path(temporary)/'root'; root.mkdir()
        (root/'cases').mkdir(); (root/'case_receipts').mkdir(); index = []
        for i in range(1440):
            key = f'manufactured-{i:04d}'; name = f'cases/{key}.npz'
            (root/name).write_bytes(f'manufactured hash fixture {i}\n'.encode())
            row = dict(key=key, file=name, sha256=package.sha(root/name), manufactured=True)
            (root/'case_receipts'/f'{key}.json').write_text(json.dumps(row)+'\n'); index.append(row)
        (root/'case_index.json').write_text(json.dumps(index)+'\n')
        bindings = package.verify_case_inventory(root)
        assert len(bindings) == 2880; checks.append('all1440raw_and1440receipt_bindings')
        raw = root/index[0]['file']; original = raw.read_bytes(); raw.write_bytes(b'altered raw case\n')
        try: package.verify_case_inventory(root)
        except ValueError as error:
            assert 'raw NPZ' in str(error); checks.append('altered_raw_case_rejected')
        else: raise AssertionError('raw corruption accepted')
        raw.write_bytes(original)
        receipt = root/'case_receipts'/f"{index[0]['key']}.json"; original = receipt.read_bytes()
        receipt.write_text(json.dumps(dict(index[0], manufactured=False))+'\n')
        try: package.verify_case_inventory(root)
        except ValueError as error:
            assert 'Per-case receipt differs' in str(error); checks.append('altered_exact_receipt_rejected')
        else: raise AssertionError('receipt corruption accepted')
        receipt.write_bytes(original)
        extra = root/'cases'/'unindexed.npz'; extra.write_bytes(b'not indexed')
        try: package.verify_case_inventory(root)
        except ValueError as error:
            assert 'inventory differs' in str(error); checks.append('unindexed_case_rejected')
        else: raise AssertionError('unindexed case accepted')
        extra.unlink()
        assert package.verify_case_inventory(root, bindings) == bindings
        checks.append('restored_inventory_matches_original_binding')

        repo = Path(temporary)/'repo'; images = repo/'docs/images'; images.mkdir(parents=True)
        for name in package.FIGURES: (images/name).write_bytes(('manufactured '+name).encode())
        figures = {name: package.sha(images/name) for name in package.FIGURES}
        package.verify_figures_before_copy(root, repo, figures)
        assert all(not (root/name).exists() for name in figures)
        checks.append('missing_root_figures_valid_before_copy')
        for name in figures: package.copy_exact(images/name, root/name)
        package.verify_figures_before_copy(root, repo, figures)
        checks.append('identical_existing_root_figures_valid')
        name = sorted(figures)[0]; (root/name).write_bytes(b'changed root figure')
        try: package.verify_figures_before_copy(root, repo, figures)
        except ValueError as error:
            assert 'pre-existing root figure' in str(error); checks.append('changed_existing_root_figure_rejected')
        else: raise AssertionError('changed existing figure accepted')

        source = root/'source/docs'; source.mkdir(parents=True)
        (source/'identity_next_forecast_precheck.json').write_text('{}\n')
        (source/'identity_next_design_review.md').write_text('Manufactured review\n')
        text = '[Forecast](identity_next_forecast_precheck.json) and [Design](identity_next_design_review.md).\n'
        portable = package.portable(text)
        assert 'source/docs/identity_next_forecast_precheck.json' in portable
        assert 'source/docs/identity_next_design_review.md' in portable
        assert not package.missing_links(root/'assessment.md', portable)
        checks.append('forecast_and_design_portable_links_resolve_to_frozen_sources')
    receipt = dict(passed=True, helper_sha256=package.sha(path), tests_sha256=package.sha(__file__),
        checks=checks, manufactured_raw_files=1440, manufactured_receipts=1440,
        new_scientific_integrations=0, new_root_searches=0, live_package_executions=0,
        seconds=time.perf_counter()-started)
    (ARCHIVE/'package_guard_tests.json').write_text(json.dumps(receipt, indent=2)+'\n')
    print(json.dumps(receipt))


if __name__ == '__main__': main()
