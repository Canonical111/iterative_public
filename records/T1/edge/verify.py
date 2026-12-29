"""Recheck the rational current and sphere tests, given the eight saved torus cases."""
from pathlib import Path
from tempfile import TemporaryDirectory
import sys
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root/'src'))
if not __debug__: raise SystemExit('Use Python without -O')
import current, sphere

def main():
    with TemporaryDirectory() as d:
        out=Path(d)
        current.verify(out)
        sphere.certify(out,root/'verified.json',require=True,regions=True)
        for path in (root/'current_check.json',root/'sphere.json',root.parent/'coverage/606027/sphere.csv'):
            if (out/path.name).read_bytes()!=path.read_bytes():
                raise SystemExit(f'Difference in {path.name}')
    print('The spin-one norm and all eight sphere tests match the saved record.')
if __name__=='__main__':main()
