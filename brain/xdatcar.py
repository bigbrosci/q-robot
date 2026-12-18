#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Read fixed-cell VASP 5 XDATCAR files.

@author: qli.  Since 2026-12 nothing is read at import time: the functions
take an optional ``path`` (default ./XDATCAR) and the file is parsed once per
path and cached.  Block numbers start at 1; each returned line is a raw
coordinate line (the first line of a block is its "Direct configuration=").
"""
import os

import numpy as np

_CACHE = {}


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
    key = os.path.abspath(path)
    if key not in _CACHE:
        _CACHE[key] = Xdatcar(path)
    return _CACHE[key]


def get_block_num(path="XDATCAR"):
    return sum(1 for line in load(path).lines if "Direct" in line)


def get_block_from_xdatcar(num, path="XDATCAR"):
    data = load(path)
    n_start = (num - 1) * (data.ele_sum + 1) + 7
    n_end = num * (data.ele_sum + 1) + 7
    return data.lines[n_start:n_end]


def get_atom_from_xdatcar(num_block, num_atom, path="XDATCAR"):
    return get_block_from_xdatcar(num_block, path)[num_atom]


def get_atoms_from_xdatcar(num_block, num_list, path="XDATCAR"):
    block = get_block_from_xdatcar(num_block, path)
    return [block[i] for i in num_list]
