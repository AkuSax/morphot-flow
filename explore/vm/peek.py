"""Read a zip on a web server without downloading it. python peek.py URL ...   lists the names inside"""
import io
import sys
import urllib.request
import zipfile


class R(io.RawIOBase):
    """A remote file, read by byte ranges."""

    def __init__(self, u):
        q = urllib.request.Request(u, headers={"Range": "bytes=0-0", "User-Agent": "dataset-survey"})
        self.u, self.p = u, 0
        self.n = int(urllib.request.urlopen(q, timeout=60).headers["Content-Range"].split("/")[1])

    def seekable(self):
        return True

    def readable(self):
        return True

    def seek(self, o, w=0):
        self.p = o if w == 0 else self.p + o if w == 1 else self.n + o
        return self.p

    def tell(self):
        return self.p

    def readinto(self, b):
        k = min(len(b), self.n - self.p)
        if k <= 0:
            return 0
        q = urllib.request.Request(self.u, headers={"Range": f"bytes={self.p}-{self.p + k - 1}", "User-Agent": "dataset-survey"})
        d = urllib.request.urlopen(q, timeout=120).read()
        self.p += len(d)
        b[:len(d)] = d
        return len(d)


if __name__ == "__main__":
    for u in sys.argv[1:]:
        for i in zipfile.ZipFile(io.BufferedReader(R(u), 1 << 20)).infolist():
            print(i.file_size, i.filename)
