#!/usr/bin/env python3
"""Verify exactly the numerical theorem stated in this release."""
import argparse
import json
from pathlib import Path

from multipatch import get_checked
from witness_disks import check, check_blue, load, require


def main():
    base=Path(__file__).resolve().parent
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--data',type=Path,default=base/'data'/'hu-liu-coloring-32.txt')
    args=ap.parse_args()
    col=load(args.data)
    one=json.loads((base/'witness-torus.json').read_text())
    three=json.loads((base/'multipatch.json').read_text())
    require(type(one['radius']) is int and one['radius']==521000,'one-patch radius differs from that in the theorem')
    n,disjoint=check(col,one['radius'],one['witnesses'])
    require(n==31 and disjoint,'standalone red witness certificate failed')
    check_blue(col,one['radius'])
    require(type(three['patches']) is list and len(three['patches'])==3,'the theorem requires exactly three patches')
    nr,nb=get_checked(col,three)
    require((nr,nb)==(93,93),'disk count differs from that in the theorem')
    radii=[patch['radius'] for patch in three['patches']]
    require(radii==[521000,372000,304000],'the multipatch radii differ from those in the theorem')
    require(three['patches'][0]['line']==[-89000000,118100000,-6,65],
            'first patch is not centered at the published Hu--Liu progression')
    require(three['patches'][0]['witnesses']==one['witnesses'],
            'first patch does not match the standalone certificate')
    print('Verified theorem: 3 patches, radii 0.0521, 0.0372, 0.0304, 93 red and 93 blue disks.')
    print('Each edit direction requires outer area at least pi * 502241 / 100000000.')


if __name__=='__main__':
    main()
