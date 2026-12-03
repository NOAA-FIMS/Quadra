#!/usr/bin/env python3
import json
from pathlib import Path
import tempfile
import unittest
from intake import ROOT, parse_data, parse_control, verify


class IntakeTests(unittest.TestCase):
    def altered(self,name,old,new,parser):
        text=(ROOT/'data/raw'/name).read_text();self.assertIn(old,text)
        with tempfile.TemporaryDirectory() as directory:
            p=Path(directory)/name;p.write_text(text.replace(old,new,1))
            with self.assertRaises((ValueError,IndexError)):parser(p)
    def test_original(self):
        d=parse_data(ROOT/'data/raw/data.ss');parse_control(ROOT/'data/raw/control.ss')
        self.assertEqual([len(d[k]) for k in ['catches','indices','weights']],[385,125,76])
    def test_truncated(self):
        self.altered('data.ss','999\n','',parse_data)
    def test_nonfinite(self):
        self.altered('data.ss','40.43500525','nan',parse_data)
    def test_invalid_catch(self):
        self.altered('data.ss','40.43500525','-1',parse_data)
    def test_unsupported_structure(self):
        self.altered('data.ss','32   #_Nages','33   #_Nages',parse_data)
    def test_unsupported_control(self):
        self.altered('control.ss','2 # F_Method','3 # F_Method',parse_control)
    def test_trailing(self):
        self.altered('data.ss','ENDDATA','ENDDATA\n42',parse_data)
    def test_source_identity(self):
        manifest=json.loads((ROOT/'reference/source_manifest.json').read_text())
        with tempfile.TemporaryDirectory() as directory:
            d=Path(directory)
            for spec in manifest['files']:(d/spec['local']).write_bytes((ROOT/'data/raw'/spec['local']).read_bytes())
            (d/'control.ss').write_text((d/'control.ss').read_text()+'\n')
            with self.assertRaises(ValueError):verify(d,manifest)


if __name__=='__main__':unittest.main()
