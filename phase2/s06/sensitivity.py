"""Independent check of finite-frame bounds with imperfect sensitivity."""
from math import comb
import json
from pathlib import Path


def miss(k, m, sensitivity):
    # k actual errors in 12. Draw m. Miss each sampled error independently.
    return sum(comb(k,j)*comb(12-k,m-j)*(1-sensitivity)**j
               for j in range(m+1))/comb(12,m)


def upper(m, sensitivity):
    best = [1.]
    for _ in range(30):
        nxt = [0.]*(len(best)+12)
        for k in range(13):
            p = miss(k,m,sensitivity)
            for i,b in enumerate(best):
                nxt[i+k] = max(nxt[i+k],p*b)
        best = nxt
    return max(i for i,p in enumerate(best) if p>=.05)


if __name__=="__main__":
    result = {str(se): dict(upper_errors=upper(2,se), miss_one_bad_sample=miss(3,2,se))
              for se in [1,.9,.8,.7,.5,0]}
    print(result)
    Path(__file__).with_name("sensitivity.json").write_text(json.dumps(result,indent=2)+"\n")
