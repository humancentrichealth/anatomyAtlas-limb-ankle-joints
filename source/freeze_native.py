# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Finish the Windows native readback using extended-length physical paths."""
from pathlib import Path
from hashlib import sha256
import native_pipeline as n

EXTENDED=chr(92)*2+"?"+chr(92)

def path_native(path):
    p=Path(path).absolute()
    s=str(p)
    return p if len(s)<245 or s.startswith(EXTENDED) else Path(EXTENDED+s)

def long_sha(path):
    return sha256(path_native(path).read_bytes()).hexdigest()

def long_pin(path,expected=None):
    q=path_native(path)
    digest=long_sha(q)
    if expected is not None:
        assert expected==digest,(q,expected,digest)
    return {"path":str(q) if str(q).startswith(EXTENDED) else q.as_posix(),"sha256":digest,"bytes":q.stat().st_size}

n.sha=long_sha
n.pin=long_pin

from release import finish
if __name__=="__main__":
    finish()
