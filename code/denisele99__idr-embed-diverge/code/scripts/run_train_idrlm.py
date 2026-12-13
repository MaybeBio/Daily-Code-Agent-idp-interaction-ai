
import argparse
from pathlib import Path

from idr_diverge.utils.helpers import resolve_config_paths
from idr_diverge.IDR_LM_train.config import load_training_config
from idr_diverge.IDR_LM_train.idrlm_train import train_idrlm

# Command-line interface for training IDR-LM using a YAML configuration file.

def parse_args():
    parser = argparse.ArgumentParser(
        description="Train IDR-LM using a YAML configuration."
    )

    parser.add_argument(
        "--config",
        type=Path,
        required=True,
        help="Path to YAML training configuration."
    )

    args = parser.parse_args()

    args.config = args.config.resolve()

    if not args.config.is_file():
        parser.error(
            f"Config file does not exist: {args.config}"
        )

    return args


def main():
    args = parse_args()

    training_config = load_training_config(args.config)

    training_config = resolve_config_paths(
        config=training_config,
        config_path=args.config,
        path_keys={
            "train_data_path",
            "model_config_path",
            "resume_checkpoint_path",
            "checkpoint_output_dir",
            "final_model_dir"
        }
    )

    train_idrlm(training_config)


if __name__ == "__main__":
    main()