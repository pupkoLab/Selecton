import sys
import os

wd = sys.argv[1]
file = os.path.join(wd, "test.txt")
with open (file, "w") as f:
    f.close()
