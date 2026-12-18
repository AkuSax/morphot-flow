"""Small example for the methods worker. Run from the repository root:

    .\run.ps1 python -m streams.baseline.example_fold
"""
from .interface import load_store, outer_fold, save_fold


def main():
    store = load_store()
    res = outer_fold(store, "BOW_COLONMAP_HEISER2023", "fractions", tuned=True)
    print("held-out study:", res["outer_study"], "settings:", res["settings"]["key"], res["settings"]["alpha"])
    print("train slides:", len(res["train_ids"]), "test slides:", res["test_ids"])
    print("panel genes:", len(res["panel_gene_ids"]), "first three:", res["panel_gene_ids"][:3])
    print("panel sha256:", res["panel_sha256"][:16])
    for sid, val in res["pcc"].items():
        print(f"  {sid}: pcc={val:.5f} degenerate={res['n_degenerate'][sid]} shape={res['predictions'][sid].shape}")
    print("saved:", save_fold(res))


if __name__ == "__main__":
    main()
