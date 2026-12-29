#!/usr/bin/env python
# -*- coding: utf-8 -*-

from pathlib import Path

from pycaz.cyclone.jtwc import read_jtwc

SIDR = Path(__file__).parent.parent / 'examples/notebooks/resources/bio062007.txt'


def test_read_jtwc_blank_lines(tmp_path):
    """
    Blank lines in a track file should be skipped

    :return:
    """
    lines = SIDR.read_text().splitlines()
    fname = tmp_path / 'track.txt'
    fname.write_text('\n'.join(lines[:10] + ['', '  '] + lines[10:]) + '\n\n')

    assert list(read_jtwc(fname)) == list(read_jtwc(SIDR))
