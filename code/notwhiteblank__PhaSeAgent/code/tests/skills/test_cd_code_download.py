"""Public release transport: source boundaries and incomplete-response rejection."""
import importlib.util
import io
from pathlib import Path
import unittest
import tempfile

spec = importlib.util.spec_from_file_location('cd_download', Path(__file__).resolve().parents[2] / 'skills/condensate-membership-query/scripts/cd_code_download.py')
cd = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cd)


def listing(href, properties='<d:getcontentlength>3</d:getcontentlength><d:getcontenttype>text/csv</d:getcontenttype>'):
    return f'<d:multistatus xmlns:d="DAV:"><d:response><d:href>{href}</d:href><d:propstat><d:prop>{properties}</d:prop><d:status>HTTP/1.1 200 OK</d:status></d:propstat></d:response></d:multistatus>'.encode()


class DownloadTests(unittest.TestCase):
    def test_json_and_official_newline_json_are_distinguished(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / 'release.json'
            for data, expected in [('{"a": [1, 2]}', 'json'), ('{\n"a": 1\n}', 'json'),
                                   ('{"id":1}\n{"id":2}\n', 'jsonl')]:
                path.write_text(data)
                self.assertEqual(cd.validate_json(path), expected)

    def test_newline_json_does_not_hide_malformed_records(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / 'release.json'
            for data in ['{"id":1}\n{"id":', '{"id":1}\n<html>error</html>', '{"id":1}\n\n{"id":2}']:
                path.write_text(data)
                with self.subTest(data=data), self.assertRaises(ValueError):
                    cd.validate_json(path)

    def test_missing_displayname_uses_actual_href_and_preserves_encoding(self):
        rows = cd.parse_listing(listing(cd.DAV + 'protein%20table.csv'))
        self.assertEqual(rows[0]['name'], 'protein table.csv')
        self.assertEqual(rows[0]['url'], cd.DAV + 'protein%20table.csv')
        self.assertEqual(rows[0]['bytes'], 3)

    def test_external_and_encoded_path_escapes_are_rejected(self):
        for href in ['https://other.example/data.csv', cd.DAV + '%2e%2e%2fprivate.csv', '/elsewhere/data.csv']:
            with self.subTest(href=href), self.assertRaises(ValueError):
                cd.parse_listing(listing(href))

    def test_login_html_and_xml_entities_are_not_release_listings(self):
        for data in [b'<html>Sign in</html>', b'<!DOCTYPE x><d:multistatus xmlns:d="DAV:"/>']:
            with self.subTest(data=data), self.assertRaises(ValueError):
                cd.parse_listing(data)

    def test_missing_file_size_is_not_treated_as_zero(self):
        with self.assertRaises(ValueError):
            cd.parse_listing(listing(cd.DAV + 'data.csv', '<d:resourcetype/>'))

    def test_copy_returns_verified_size_and_digest(self):
        target = io.BytesIO()
        size, digest = cd.copy_bounded(io.BytesIO(b'abc'), target, 3, 3)
        self.assertEqual((size, target.getvalue()), (3, b'abc'))
        self.assertEqual(digest, 'ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad')

    def test_response_limit_and_declared_length_are_enforced(self):
        for data, expected, maximum in [(b'abcd',3,3),(b'ab',3,10),(b'abc',3,2)]:
            with self.subTest(data=data, maximum=maximum), self.assertRaises(ValueError):
                cd.copy_bounded(io.BytesIO(data), io.BytesIO(), expected, maximum)

    def test_html_payload_is_not_saved_as_a_dataset(self):
        payload = b'  <!DOCTYPE html><html>Sign in</html>'
        with self.assertRaises(ValueError):
            cd.copy_bounded(io.BytesIO(payload), io.BytesIO(), len(payload), 100)


if __name__ == '__main__':
    unittest.main()
