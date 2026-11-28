#!/usr/bin/env python3
"""Stream a compressed or plain sequencing file; no assembly is done here."""
import gzip
import shutil
import sys
with open(sys.argv[1], 'rb') as probe:
    compressed = probe.read(2) == b'\x1f\x8b'
with (gzip.open(sys.argv[1], 'rb') if compressed else open(sys.argv[1], 'rb')) as source:
    shutil.copyfileobj(source, sys.stdout.buffer, 1024 * 1024)
