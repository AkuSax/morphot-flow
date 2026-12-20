"""Count balanced training sets after reserving two separate 2+2 panels."""
from math import comb


def counts(ipf, controls):
    a, b = ipf - 4, controls - 4
    if min(a, b) < 0:
        raise ValueError("Insufficient evaluation donors")
    four = comb(a, 2) * comb(b, 2)
    eight = comb(a, 4) * comb(b, 4)
    return four, eight, eight * comb(4, 2) ** 2


if __name__ == "__main__":
    for candidate in [(7, 6), (8, 8), (9, 8), (11, 8)]:
        print(candidate, counts(*candidate))
