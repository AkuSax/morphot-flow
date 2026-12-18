"""Encoder inventory for the vision stream. Values come from anonymous Hugging Face API
metadata (file sizes, revision SHAs, licence tags, gated flag) fetched without credentials,
and from public model-card page summaries. Gated repositories were not read directly
(anonymous access returns 'restricted'), so their architecture fields are page-summary
evidence, not file-verified. Anything not stated in a source is marked UNVERIFIED.
Writes results/vision/encoder_inventory.csv and results/vision/encoder_inventory.md.
"""
import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT_CSV = ROOT / "results/vision/encoder_inventory.csv"
OUT_MD = ROOT / "results/vision/encoder_inventory.md"
HF = "https://huggingface.co/"

# fields: name, repo, revision (HF sha at fetch), licence, access, main_file_bytes, dim,
# input_norm, pretraining, overlap_risk, sources, status_note
ROWS = [
    ("UNI", "MahmoodLab/UNI", "b55a5ec6cade1a39edfe6534189a9b8ca7a022f0", "CC-BY-NC-ND-4.0",
     "gated (auto); login + accept terms", 1213527781, "1024 (ViT-L/16)",
     "224; ImageNet mean/std (page)", "Mass-100K: ~100k H&E WSIs, MGB/BWH private + GTEx (page summary)",
     "GTEx overlap possible; HEST overlap UNVERIFIED", HF + "MahmoodLab/UNI", "page summary"),
    ("UNI2-h", "MahmoodLab/UNI2-h", "d517a8dd47902dd7c308b3c36f63bce47e7b9a43", "CC-BY-NC-ND-4.0",
     "gated (auto); login + accept", 2725669217, "1536 (ViT-H/14, 681M)",
     "224; ImageNet mean/std (page)", "MGB private, >200M tiles (page; slide count given as 300k and 350k)",
     "HEST overlap UNVERIFIED", HF + "MahmoodLab/UNI2-h", "page summary"),
    ("CONCH", "MahmoodLab/CONCH", "f9ca9f877171a28ade80228fb195ac5d79003357", "CC-BY-NC-ND-4.0",
     "gated (auto); login + accept", 802235437, "512 UNVERIFIED (ViT-B/16 vision tower)",
     "UNVERIFIED (not on page)", "1.17M image-caption pairs from PMC-OA + internal (page)",
     "PMC-OA figures; HEST overlap UNVERIFIED", HF + "MahmoodLab/CONCH", "page summary; vision-language"),
    ("Virchow2", "paige-ai/Virchow2", "3158645804b69e3f3bc4439d4116edddf0840a72", "CC-BY-NC-ND-4.0",
     "gated (auto); share HF info + accept", 2525001112, "2560 (cls + mean patch tokens of 1280-d, ViT-H/14, 4 registers)",
     "224; timm config (values UNVERIFIED)", "MSKCC internal, 3.1M WSIs (page)", "HEST overlap UNVERIFIED",
     HF + "paige-ai/Virchow2", "page summary"),
    ("Prov-GigaPath tile", "prov-gigapath/prov-gigapath", "64f9e26c15019f2d4f6d9113c6822f88bb16b01b", "Apache-2.0 (HF tag; page)",
     "gated (auto); accept + HF_TOKEN per page", 4540023137, "1536 UNVERIFIED (ViT-g; not stated on page)",
     "resize 256, centre-crop 224; ImageNet mean/std (page)",
     "Providence 171,189 WSIs, 1.3B tiles (Nature 2024 paper, search summary)", "TCGA used for evaluation; HEST overlap UNVERIFIED",
     HF + "prov-gigapath/prov-gigapath; https://pubmed.ncbi.nlm.nih.gov/38778098/", "page summary"),
    ("H-optimus-0", "bioptimus/H-optimus-0", "c0891d98f28e4c6554bae192a6ddd71751e0c03b", "Apache-2.0 (HF tag; page)",
     "gated (auto); accept", 4539305018, "1536 (ViT-g/14, 1.1B)",
     "224 at 0.5 um/px; mean (0.707223,0.578729,0.703617) std (0.211883,0.230117,0.177517) (page)",
     ">500k H&E WSIs, proprietary (page)", "HEST overlap UNVERIFIED", HF + "bioptimus/H-optimus-0", "page summary"),
    ("H-optimus-1", "bioptimus/H-optimus-1", "73eae5560d9850d978f7289a1585a91a90dd7cf1", "CC-BY-NC-ND-4.0",
     "gated (manual); accept", 4539151464, "1536 (ViT-g/14, 1.1B)",
     "224 at 0.5 um/px; same mean/std as H-optimus-0 (page)", ">1M slides, >800k patients, proprietary (page)",
     "HEST overlap UNVERIFIED", HF + "bioptimus/H-optimus-1", "page summary; too large for CPU budget"),
    ("H0-mini", "bioptimus/H0-mini", "0a469f8b4cdadc5252c5c4537993ba4309beb59c", "CC-BY-NC-ND-4.0",
     "gated (manual); accept; derivatives forbidden", 342974184, "768 CLS (1536 with mean-patch concat), ViT-B/14, distilled from H-optimus-0",
     "224 at 0.5 um/px (page); normalization UNVERIFIED (from config in gated repo)",
     "PanCancer40M: ~43M tiles from 6,093 TCGA slides (page)", "TCGA overlap with HEST UNVERIFIED",
     HF + "bioptimus/H0-mini", "page summary; PRIMARY CANDIDATE"),
    ("Phikon", "owkin/phikon", "057cc0295895c2df3dd7681a89680da6015cbefe", "Owkin Non-Commercial licence (other): non-profit research; Results shared for Non-Commercial purposes under ShareAlike with attribution; other uses need Owkin approval; read 2026-12-16",
     "anonymous (user approved download 2026-12-16)", 345579424, "768 (ViT-B/16, iBOT)", "UNVERIFIED (preprocessor not fetched)",
     "40M TCGA tiles, 6k WSIs (model card)", "high TCGA overlap risk if HEST contains TCGA slides (UNVERIFIED)",
     HF + "owkin/phikon", "model card README read"),
    ("Phikon-v2", "owkin/phikon-v2", "2ae989a9c40cffaa27f0a6cb29cc94d1d6f9a5fd", "Owkin Non-Commercial licence (other), as Phikon",
     "anonymous", 1213455560, "1024 (ViT-L/16 DINOv2)", "UNVERIFIED (preprocessor_config not fetched)",
     "PANCAN-XL 456M tiles from ~60k WSIs: TCGA 29,502, CPTAC 6,193, GTEx 13,302 (model card)",
     "TCGA/CPTAC/GTEx overlap with HEST UNVERIFIED", HF + "owkin/phikon-v2", "model card README read"),
    ("Midnight-12k", "kaiko-ai/midnight", "adc6b15679c981cce6f9b018bbad09d16eeeda9f", "MIT",
     "anonymous", 4546005432, "1536 hidden (CLS + mean patch = 3072), DINOv2 40 layers, patch 14",
     "224, mean/std 0.5 (model card)", "TCGA 12k WSIs, public FFPE only (model card)",
     "TCGA overlap with HEST UNVERIFIED", HF + "kaiko-ai/midnight", "model card read; too large for CPU budget"),
    ("Hibou-B", "histai/hibou-b", "7fdc8cce365ebfd9e7e60ee6ee9a8d4d59388f3c", "Apache-2.0",
     "gated (auto); accept; custom_code", 342988656, "768 (ViT-B/14 DINOv2 w/ registers)",
     "UNVERIFIED (gated repo; custom code)", "private; 1.2B images per page; WSI count not stated",
     "HEST overlap UNVERIFIED", HF + "histai/hibou-b", "page summary; FALLBACK CANDIDATE"),
    ("Hibou-L", "histai/hibou-L", "31a3b9fee16554c8552cb643d311733bce8faf7c", "Apache-2.0",
     "gated (auto); accept; custom_code", 1214686200, "1024 (ViT-L DINOv2 w/ registers)",
     "UNVERIFIED", "private; 1.2B images per page", "HEST overlap UNVERIFIED", HF + "histai/hibou-L", "page summary"),
    ("Lunit DINO ViT-S/16 (re-upload)", "1aurent/vit_small_patch16_224.lunit_dino", "5932f87eea1ef29723e62bf279cc4345f3a81622",
     "other (lunit non-commercial per card; upstream LICENSE unread)", "anonymous (third-party re-upload)", 86676336, "384",
     "224; UNVERIFIED", "33M patches, multi-source (re-upload card; upstream lunit-io/benchmark-ssl-pathology)",
     "HEST overlap UNVERIFIED", HF + "1aurent/vit_small_patch16_224.lunit_dino", "not official Lunit repo"),
    ("CTransPath (mirror)", "1aurent/swin_tiny_patch4_window7_224.CTransPath", "61bba4fa42592fb75c322bf0cef3506d898b25e4",
     "GPL-3.0 tag; upstream wording says non-commercial academic", "anonymous (unofficial mirror)", 111214752, "768 (Swin-T)",
     "UNVERIFIED", "15M patches from PAIP and TCGA (search summary)", "TCGA overlap UNVERIFIED",
     HF + "1aurent/swin_tiny_patch4_window7_224.CTransPath", "mirror; official weights on GitHub"),
    ("TCGA-BRCA DINO ViT-S/16 (re-upload)", "1aurent/vit_small_patch16_256.tcga_brca_dino", "5932ef37d641700d111cce21171702243fcda5f1",
     "GPL-3.0", "anonymous", 86676336, "384; input fixed 256", "mean/std 0.5 (config)",
     "2M patches from TCGA-BRCA only (model card)", "TCGA-BRCA; high overlap if HEST has TCGA", HF + "1aurent/vit_small_patch16_256.tcga_brca_dino",
     "model card read"),
]

HEADER = ["name", "repo", "revision_sha", "licence", "access", "main_weight_bytes", "embedding_dim",
          "input_and_normalisation", "pretraining_data", "overlap_risk", "sources", "status_note"]


def main():
    OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
    with OUT_CSV.open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(HEADER)
        w.writerows(ROWS)
    lines = ["| Encoder | Repo@rev (short) | Licence | Access | Main file (MB) | Dim | Input / norm | Pretraining | Overlap | Note |",
             "|---|---|---|---|---|---|---|---|---|---|"]
    for r in ROWS:
        lines.append(f"| {r[0]} | `{r[1]}`@{r[2][:8]} | {r[3]} | {r[4]} | {r[5]/1e6:.0f} | {r[6]} | {r[7]} | {r[8]} | {r[9]} | {r[11]} |")
    OUT_MD.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("wrote", OUT_CSV, OUT_MD, len(ROWS), "rows")


if __name__ == "__main__":
    main()
