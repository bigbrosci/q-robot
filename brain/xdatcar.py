#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Read fixed-cell VASP 5 XDATCAR files.

@author: qli.  Since 2026-12 nothing is read at import time: the functions
take an optional ``path`` (default ./XDATCAR) and the file is parsed once per
file version and cached.  Block numbers start at 1; each returned line is a raw
coordinate line (the first line of a block is its "Direct configuration=").
"""
import os
from functools import lru_cache
from pathlib import Path

import numpy as np



def split_l(line):
    return line.strip().split()


class Xdatcar:
    def __init__(self, path="XDATCAR"):
        if not os.path.isfile(path):
            raise FileNotFoundError("There is no XDATCAR file: %s" % os.path.abspath(path))
        with open(path) as handle:
            self.lines = handle.readlines()
        lines = self.lines
        self.system = lines[0]
        self.scale = float(split_l(lines[1])[0])
        la = [np.array([float(i) for i in split_l(lines[k])]) for k in (2, 3, 4)]
        self.vector = np.transpose(np.array(la))
        self.elements = split_l(lines[5])
        self.ele_num = [int(i) for i in split_l(lines[6])]
        self.ele_sum = sum(self.ele_num)
        # number of ionic steps stored in the file
        self.num_block = (len(lines) - 7) // (self.ele_sum + 1)


def load(path="XDATCAR"):
    resolved = Path(path).resolve()
    stat = resolved.stat()
    return _load_version(resolved, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns)


@lru_cache(maxsize=2)
def _load_version(path, inode, size, modified, changed):
    return Xdatcar(path)


def get_block_num(path="XDATCAR"):
    """Count complete frames only, ignoring any unfinished final frame."""
    return load(path).num_block


def get_block_from_xdatcar(num, path="XDATCAR"):
    data = load(path)
    if not 1 <= num <= data.num_block:
        raise IndexError(f"Frame {num} outside complete frames 1..{data.num_block}")
    n_start = (num - 1) * (data.ele_sum + 1) + 7
    n_end = num * (data.ele_sum + 1) + 7
    return data.lines[n_start:n_end]


def get_atom_from_xdatcar(num_block, num_atom, path="XDATCAR"):
    return get_block_from_xdatcar(num_block, path)[num_atom]


def get_atoms_from_xdatcar(num_block, num_list, path="XDATCAR"):
    block = get_block_from_xdatcar(num_block, path)
    return [block[i] for i in num_list]
