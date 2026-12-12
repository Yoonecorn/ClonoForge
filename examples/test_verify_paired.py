import hashlib
import json
from pathlib import Path
import tempfile
import unittest

from verify_paired import verify


class PairedReceiptTests(unittest.TestCase):
    def setUp(self):
        work = tempfile.TemporaryDirectory()
        self.addCleanup(work.cleanup)
        self.root = Path(work.name)

        def write(name, data):
            (self.root / name).write_bytes(data)
            return {'bytes': len(data), 'sha256': hashlib.sha256(data).hexdigest()}

        qualified = write('qualified.fastq', b'@x\nAC\n+\nII\n@y\nTG\n+\nII\n@z\nAC\n+\nII\n')
        consensus_name = 'm3_consensus-pass.fastq'
        consensus = write(consensus_name, b'@TT\nAC\n+\nII\n@AA\nTG\n+\nII\n')
        nested = {'success': True, 'files': [dict(consensus, name=consensus_name, records=2)]}
        manifest = write('m3_completion.json', json.dumps(nested).encode())
        self.receipt = {
            'complete': True,
            'schema': 'clonoforge-m4-preliminary-v1',
            'configuration': {'max_group': 50},
            'counts': {**dict.fromkeys([
                'invalid_key', 'short_target', 'primer_miss', 'too_short', 'too_many_n',
                'low_quality', 'group_excluded', 'group_excluded_groups', 'oversize_records',
                'oversize_groups', 'unequal_records', 'unequal_groups',
            ], 0), 'pairs': 3, 'candidates': 3, 'qualified': 3, 'qualified_groups': 2},
            'files': {'qualified.fastq': qualified, 'm3_completion.json': manifest, consensus_name: consensus},
        }

    def verify_receipt(self):
        (self.root / 'completion.json').write_text(json.dumps(self.receipt))
        return verify(self.root)

    def test_three_pairs_and_valid_mixed_exclusions(self):
        result = self.verify_receipt()
        self.assertEqual(result['status'], 'PASS')
        self.assertEqual(result['counts']['qualified'], 3)
        self.assertEqual(result['counts']['qualified_groups'], 2)

        self.receipt['schema'] = 'clonoforge-paired-v2'
        self.receipt['configuration']['max_group'] = 2
        self.receipt['counts'].update(
            pairs=8, candidates=8, group_excluded=5, group_excluded_groups=2,
            oversize_records=3, oversize_groups=1, unequal_records=2, unequal_groups=1,
            assembled=0, assembly_no_overlap=0, assembly_ambiguous=0,
        )
        self.assertEqual(self.verify_receipt()['status'], 'PASS')

    def test_assembly_counts_follow_filter_order(self):
        self.receipt['schema'] = 'clonoforge-paired-v2'
        counts = self.receipt['counts']
        counts.update(assembly_no_overlap=0, assembly_ambiguous=0, assembled=1)
        with self.assertRaisesRegex(ValueError, 'without assembly'):
            self.verify_receipt()
        config = self.receipt['configuration']
        config.update(assembly={'min_overlap': 4}, key_start=0, key_len=2, trim=2,
                      primer_iupac='ACGT', primer=None)
        counts.update(pairs=7, short_target=1, primer_miss=1, assembly_no_overlap=1, assembly_ambiguous=1)
        for assembled in (4, 5):
            counts['assembled'] = assembled
            self.assertEqual(self.verify_receipt()['status'], 'PASS')
        for assembled in (0, 3, 6, 51):
            counts['assembled'] = assembled
            with self.assertRaisesRegex(ValueError, 'assembled count'):
                self.verify_receipt()

        # With a short primer only the preassembly exit is possible.
        config['primer_iupac'] = 'ACR'
        counts['assembled'] = 4
        self.assertEqual(self.verify_receipt()['status'], 'PASS')
        counts['assembled'] = 5
        with self.assertRaisesRegex(ValueError, 'assembled count'):
            self.verify_receipt()
        # A valid key past the trim guarantees material for assembly.
        config.update(trim=1, primer_iupac='ACGT')
        self.assertEqual(self.verify_receipt()['status'], 'PASS')
        counts['assembled'] = 4
        with self.assertRaisesRegex(ValueError, 'assembled count'):
            self.verify_receipt()

    def test_exclusion_totals_and_count_types(self):
        counts = self.receipt['counts'].copy()
        for key, value, reason in [
            ('oversize_records', 51, 'excluded record accounting'),
            ('unequal_groups', 1, 'excluded group accounting'),
            ('oversize_records', True, 'nonnegative integer'),
            ('unequal_records', 0.0, 'nonnegative integer'),
            ('group_excluded_groups', -1, 'nonnegative integer'),
        ]:
            with self.subTest(key=key, value=value):
                self.receipt['counts'] = {**counts, key: value}
                with self.assertRaisesRegex(ValueError, reason):
                    self.verify_receipt()

    def test_group_size_bounds_even_when_exclusion_sums_match(self):
        self.receipt['configuration']['max_group'] = 2
        counts = self.receipt['counts'].copy()
        for category, records, groups in [
            ('oversize', 2, 1), ('oversize', 3, 0), ('unequal', 1, 1), ('unequal', 3, 1),
        ]:
            with self.subTest(category=category, records=records, groups=groups):
                self.receipt['counts'] = {
                    **counts,
                    'pairs': 3 + records, 'candidates': 3 + records,
                    'group_excluded': records, 'group_excluded_groups': groups,
                    f'{category}_records': records, f'{category}_groups': groups,
                }
                with self.assertRaisesRegex(ValueError, f'{category} group size'):
                    self.verify_receipt()
        self.receipt['counts'] = counts
        self.receipt['configuration']['max_group'] = 1
        with self.assertRaisesRegex(ValueError, 'qualified group size'):
            self.verify_receipt()
