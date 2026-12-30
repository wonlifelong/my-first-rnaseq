import unittest
from unittest.mock import patch, Mock
import requests
from scripts.plant_annotation import fetch_resource


class AnnotationDownload(unittest.TestCase):
    @patch("requests.get")
    def test_error_pages(self, get):
        for data in (b"", b" <html>maintenance", b"Query ERROR: bad dataset"):
            get.return_value.content = data
            with self.assertRaises(ValueError):
                fetch_resource("martgo", "https://example.org")
        get.return_value.content = b"not a compressed file"
        with self.assertRaises(ValueError):
            fetch_resource("go.tar.gz", "https://example.org")

    @patch("time.sleep")
    @patch("requests.get")
    def test_transient(self, get, sleep):
        get.side_effect = [requests.Timeout(), Mock(content=b"table")]
        self.assertEqual(fetch_resource("martds", "https://example.org"), b"table")
        sleep.assert_called_once()
        get.side_effect = requests.Timeout()
        with self.assertRaises(ValueError):
            fetch_resource("martds", "https://example.org")
        self.assertEqual(get.call_count, 5)
