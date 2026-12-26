#!/usr/bin/env python3
"""Positive and negative checks for the released integer verifiers."""
from copy import deepcopy
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from multipatch import get_checked
from witness_disks import check,load

ROOT=Path(__file__).resolve().parent
DATA=ROOT/'data'/'hu-liu-coloring-32.txt'


class VerifierTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.color=load(DATA)
        cls.one=json.loads((ROOT/'witness-torus.json').read_text())
        cls.three=json.loads((ROOT/'multipatch.json').read_text())

    def test_valid(self):
        self.assertEqual(check(self.color,self.one['radius'],self.one['witnesses']),(31,True))
        self.assertEqual(get_checked(self.color,self.three),(93,93))

    def test_invalid_numeric_types(self):
        for field in range(6):
            for replace in [False,True,0.99,1.0]:
                with self.subTest(field=field,replace=replace):
                    ws=deepcopy(self.one['witnesses'])
                    ws[0][field]=replace
                    with self.assertRaises(ValueError):
                        check(self.color,self.one['radius'],ws)
        for radius in [521000.0,True,False]:
            with self.subTest(radius=radius):
                with self.assertRaises(ValueError):
                    check(self.color,radius,self.one['witnesses'])

    def test_invalid_arity_denominator_and_geometry(self):
        for row in [self.one['witnesses'][0]+[0],self.one['witnesses'][0][:-1],
                    [0,0,0,0,0,1], [0,1000,0,0,1,1]]:
            ws=deepcopy(self.one['witnesses'])
            ws[0]=row
            with self.subTest(row=row):
                with self.assertRaises(ValueError):
                    check(self.color,self.one['radius'],ws)
        c=deepcopy(self.three)
        c['patches'].append(c['patches'][-1])
        with self.assertRaisesRegex(ValueError,'cross-patch'):
            get_checked(self.color,c)

    def test_modified_upstream_data(self):
        with TemporaryDirectory() as tmp:
            p=Path(tmp)/'invalid.txt'
            p.write_bytes(DATA.read_bytes()+b'\n')
            with self.assertRaisesRegex(ValueError,'SHA-256'):
                load(p)


if __name__=='__main__':
    unittest.main()
