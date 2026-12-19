"""Check hierarchy parsing that determines the bacterial denominator."""
import importlib.util
from pathlib import Path
import tempfile
import unittest

spec = importlib.util.spec_from_file_location('detritus', Path(__file__).resolve().parents[1] / 'scripts/analyze_physalia_detritus.py')
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


class TestKrakenTree(unittest.TestCase):
    def test_bacterial_ancestry_excludes_other_domains_and_preserves_high_ranks(self):
        rows = [('0', 50, 50, 'U', 'unclassified'), ('1', 100, 0, 'R', 'root'),
                ('2', 60, 10, 'D', '  Bacteria'), ('662', 50, 0, 'G', '    Vibrio'),
                ('666', 50, 50, 'S', '      Vibrio species'),
                ('2759', 40, 0, 'D', '  Eukaryota'), ('9605', 40, 40, 'G', '    Homo')]
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / 'report.tsv'
            p.write_text(''.join(f'0\t{c}\t{d}\t0\t0\t{r}\t{t}\t{n}\n' for t,c,d,r,n in rows))
            taxa, genera = module.kraken_tree(p)
            self.assertEqual(set(genera), {'Vibrio'})
            self.assertTrue(taxa['666']['bacterial'])
            self.assertFalse(taxa['9605']['bacterial'])
            self.assertEqual(genera['Vibrio']['clade'] / taxa['2']['clade'], 50/60)
            p.write_text(p.read_text().replace('0\t60\t10', '0\t61\t10'))
            with self.assertRaisesRegex(ValueError, 'does not sum'):
                module.kraken_tree(p)


if __name__ == '__main__':
    unittest.main()
