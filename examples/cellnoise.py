"""Writes a 256x256 grayscale cell noise texture to a file in pgm format
(see http://netpbm.sourceforge.net/doc/pgm.html)
"""
# $Id: cellnoise.py $

import sys
from noise import _cellular 

if len(sys.argv) not in (2, 3) or '--help' in sys.argv or '-h' in sys.argv:
	print()
	print(__doc__)
	raise SystemExit

if len(sys.argv) < 2:
    print('Usage: python cellular_texture.py OUTPUT_FILE.pgm')
    sys.exit(1)

filename = sys.argv[1]
size = 256
scale = 16.0 

with open(filename, 'wt') as f:
    f.write('P2\n')             
    f.write(f'{size} {size}\n')
    f.write('255\n')            

    for y in range(size):
        for x in range(size):
            val = _cellular.noise2(x / scale, y / scale)
            brightness = int((1.0 - min(val, 1.0)) * 255)
            f.write(f"{brightness}\n")

print(f"Texture saved to {filename}")