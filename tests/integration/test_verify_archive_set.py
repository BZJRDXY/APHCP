import hashlib
import importlib.util
import json
import os
from pathlib import Path
import tempfile
import unittest

source = Path(__file__).resolve().parents[2] / 'scripts' / 'verify_archive_set.py'
spec = importlib.util.spec_from_file_location('archive', source if source.exists() else Path(__file__).with_name('verify_archive_set.py'))
archive = importlib.util.module_from_spec(spec)
spec.loader.exec_module(archive)


class ArchiveTest(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.base = Path(temp.name).resolve()
        self.target = self.base / 'fresh'
        self.inventory = self.base / 'inventory.json'
        self.sha = hashlib.sha256(b'abc').hexdigest()
        self.scope = dict(id='a'*64, files={'folder/file':[self.sha,3]},
                          stamp=hashlib.sha256(json.dumps({'/folder/file':self.sha},separators=(',',':')).encode()).hexdigest())
        self.data = dict(format=1, repository='b'*64, snapshots={'one':self.scope})
        self.calls = []

    def parse(self):
        self.inventory.write_text(json.dumps(self.data))
        return archive.load(self.inventory, archive.digest(self.inventory))

    def fake(self, *cmd):
        self.calls.append(cmd[0])
        if cmd[0] == 'cat':
            return json.dumps(dict(id='b'*64))
        if cmd[0] == 'snapshots':
            return json.dumps([dict(id='a'*64)])
        self.assertEqual(cmd[0:3],('restore','a'*64,'--target'))
        self.assertEqual(cmd[4],'--verify')
        folder = Path(cmd[3]) / 'folder'
        folder.mkdir()
        (folder/'file').write_bytes(b'abc')

    def test_wrong_inventory(self):
        self.assertEqual(self.parse(),self.data)
        with self.assertRaises(ValueError):
            archive.load(self.inventory,'0'*64)
        self.scope['stamp'] = '0'*64
        with self.assertRaises(ValueError):
            self.parse()

    def test_path(self):
        for name in ('/abs','../oops','a/../b','C:/tmp','a\\b','a//b'):
            self.scope['files']={name:[self.sha,3]}
            with self.assertRaisesRegex(ValueError,'member path'):
                self.parse()

    def test_wrong_archive(self):
        for field in ('repository','id'):
            data=self.parse()
            (data if field=='repository' else data['snapshots']['one'])[field]='c'*64
            with self.assertRaises(ValueError):
                archive.check_repository(data,['one'],self.fake)
            self.assertNotIn('restore',self.calls)

    def test_missing_corrupt_extra(self):
        folder=self.base/'folder'
        folder.mkdir()
        root=self.target
        folder.rename(root)
        with self.assertRaisesRegex(ValueError,'missing'):
            archive.verify(root,self.scope)
        (root/'folder').mkdir()
        (root/'folder/file').write_bytes(b'bad')
        with self.assertRaisesRegex(ValueError,'mismatch'):
            archive.verify(root,self.scope)
        (root/'folder/file').write_bytes(b'abc')
        (root/'extra').touch()
        with self.assertRaisesRegex(ValueError,'unexpected'):
            archive.verify(root,self.scope)

    @unittest.skipUnless(os.name=='posix','POSIX links')
    def test_link(self):
        self.target.mkdir()
        (self.target/'folder').symlink_to(self.base, target_is_directory=True)
        with self.assertRaisesRegex(ValueError,'link'):
            archive.verify(self.target,self.scope)

    @unittest.skipUnless(os.name=='posix','POSIX directory lock')
    def test_interruption_and_repeat(self):
        def fail(*cmd):
            out=self.fake(*cmd)
            if cmd[0]=='restore':
                raise InterruptedError()
            return out
        with self.assertRaises(InterruptedError):
            archive.restore(self.target,self.data,['one'],fail)
        self.assertFalse((self.target/'one').exists())
        self.assertEqual(len(list(self.target.glob('.one-incomplete-*'))),1)
        for _ in range(2):
            self.assertEqual(archive.restore(self.target,self.data,['one'],self.fake)['one']['bytes'],3)
        (self.target/'one/folder/file').write_bytes(b'bad')
        with self.assertRaisesRegex(ValueError,'mismatch'):
            archive.restore(self.target,self.data,['one'],self.fake)
        self.assertEqual(self.calls.count('restore'),2)


if __name__=='__main__':
    unittest.main()
