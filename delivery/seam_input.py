"""The unmodified 68-job front from mk55e. Only used for historical regression."""
import json,gzip
from hashlib import sha256
from fractions import Fraction
from pathlib import Path
file=Path(__file__).with_name("mk55e.front.json.gz")
digest="39a917dc00d5f5699180ba651f8432cf8cc2ffaff56a243d289cab06e482801f"
target=Fraction(3552290202310661029,2049983375608668702)
