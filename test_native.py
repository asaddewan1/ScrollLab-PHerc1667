"""Offline checks for the native renderer process contract."""
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
import subprocess
import unittest
from native_render import launch, portable
from verify_scrolllab import layers

class NativeTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)
        self.dst = self.folder/'native'
        self.dst.mkdir()

    def test_reject_unknown_archive(self):
        path = self.folder/'other.zip'
        path.write_bytes(b'unverified')
        with self.assertRaises(ValueError), portable(path):
            self.fail('unverified archive invoked')

    def test_timeout_even_when_log_complete(self):
        (self.dst/'published.log').write_text('tile 6/6 (100%)')
        with patch('native_render.subprocess.run',side_effect=subprocess.TimeoutExpired(['test'],5)):
            with self.assertRaisesRegex(RuntimeError,'No preview'):
                launch(['test'],self.dst,'published',5)
        self.assertEqual((self.dst/'run.txt').read_text(),'published timeout\n')
        with self.assertRaisesRegex(ValueError,'clean exit'):
            layers(self.folder)

    def test_nonzero(self):
        with patch('native_render.subprocess.run',side_effect=subprocess.CalledProcessError(2,['test'])):
            with self.assertRaises(subprocess.CalledProcessError):
                launch(['test'],self.dst,'direct',60)
        self.assertEqual((self.dst/'run.txt').read_text(),'direct failed 2\n')

    def test_success(self):
        with patch('native_render.subprocess.run') as run:
            launch(['test'],self.dst,'published',60)
            run.assert_called_once_with(['test'],check=True,timeout=60)
        self.assertEqual((self.dst/'run.txt').read_text(),'published exited\n')

if __name__=='__main__':
    unittest.main()
