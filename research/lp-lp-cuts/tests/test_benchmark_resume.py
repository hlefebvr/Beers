import contextlib
import io
import unittest
from unittest.mock import patch
from experiments.benchmark import benchmark


class BenchmarkResumeTests(unittest.TestCase):
    def test_reuses_complete_domains_without_resolving_methods(self):
        with contextlib.redirect_stdout(io.StringIO()):
            rows=benchmark(0,1,False,methods=['hpr'])
            with patch('experiments.benchmark.run_method') as run:
                resumed=benchmark(0,1,False,methods=['hpr'],completed_records=rows)
                run.assert_not_called()
        self.assertEqual(rows,resumed)

    def test_rejects_duplicate_or_incompatible_checkpoint(self):
        with contextlib.redirect_stdout(io.StringIO()):
            rows=benchmark(0,1,False,methods=['hpr'])
        with self.assertRaises(ValueError):
            benchmark(0,1,False,methods=['hpr'],completed_records=rows+[rows[0]])
        with self.assertRaises(ValueError):
            benchmark(0,1,False,methods=['hpr','value'],completed_records=rows)


if __name__=='__main__':
    unittest.main()
