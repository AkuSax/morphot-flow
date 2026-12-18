import gzip
import unittest
from unittest.mock import patch

from phase2.data import probe


class ProbeTests(unittest.TestCase):
    @patch.object(probe.requests, "get")
    def test_range_required(self, get):
        response = get.return_value.__enter__.return_value
        response.status_code = 200
        with self.assertRaises(ValueError):
            probe._header()
        response.iter_content.assert_not_called()

    @patch.object(probe.requests, "get")
    def test_chunked_header(self, get):
        response = get.return_value.__enter__.return_value
        response.status_code = 206
        data = gzip.compress(b'"Subject_Identity"\t"Library_Identity"\r\nDisease_Identity\n')
        response.iter_content.return_value = [data[:10], data[10:]]
        fields = probe._header()
        self.assertTrue(fields["Subject_Identity"])
        self.assertFalse(fields["Disease_Identity"])

    @patch.object(probe, "_schema_status", return_value=401)
    @patch.object(probe, "_read", side_effect=OSError("private"))
    def test_failed_checks_do_not_leak_or_block_other_checks(self, read, schema):
        report = probe.probe()
        self.assertEqual(report["schema_http"], 401)
        self.assertEqual(report["series"], "unavailable")
        self.assertNotIn("private", str(report))
