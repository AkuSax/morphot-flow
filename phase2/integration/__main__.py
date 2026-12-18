import argparse

from .benchmark import evaluate
from .records import run_experiment, verify


def main():
    parser = argparse.ArgumentParser(description="Run or verify the offline synthetic benchmark.")
    parser.add_argument("run", help="unique local ID starting with exp-")
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--draws", type=int, default=5)
    parser.add_argument("--verify", action="store_true", help="check an existing record and artifacts")
    args = parser.parse_args()
    record = verify(args.run) if args.verify else run_experiment(args.run, args.seed, args.draws, evaluate)
    print(args.run, "synthetic", record["status"], len(record["metrics"]), "fits",
          "k=0 unavailable", "config", record["config_sha256"])


if __name__ == "__main__":
    main()
