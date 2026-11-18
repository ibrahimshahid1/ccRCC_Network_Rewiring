"""Published CTM renal texture classifier; exploratory predictions, not purity.

Architecture/class order/preprocessing follow the authors' source at
https://github.com/vahvero/RCC_textures_and_lymphocytes_publication_image_analysis
commit f01a4a8468cd11c9991588f0c6c452f0286974f3 (MIT). The ResNet18 backbone
follows torchvision v0.12.0's standard BasicBlock topology (BSD-3-Clause):
https://github.com/pytorch/vision/blob/v0.12.0/torchvision/models/resnet.py

Native 256x256 RGB uint8 contexts become float32 RGB/255. No resize, stain
normalization, ImageNet normalization, or authors' cancer-favoring postprocessing
is applied. The calling WSI workflow must record/check the physical pixel scale.
H/V augmentation scores are an added sensitivity analysis, not published CTM
probability calibration. TCGA overlap precludes independent cohort validation.
"""
from __future__ import annotations

import argparse
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
import hashlib
import json
import os
from pathlib import Path
import platform
import tempfile
from typing import Any
import urllib.request

import numpy as np
from PIL import Image
import torch
from torch import nn


SOURCE_COMMIT = "f01a4a8468cd11c9991588f0c6c452f0286974f3"
SOURCE_URL = "https://github.com/vahvero/RCC_textures_and_lymphocytes_publication_image_analysis"
CHECKPOINT_NAME = "resnet18_tissue_classification.pth"
CHECKPOINT_URL = f"https://zenodo.org/records/7898308/files/{CHECKPOINT_NAME}?download=1"
CHECKPOINT_BYTES = 45_851_035
CHECKPOINT_MD5 = "4e4b17f716956dbd1ca20d1476dd1a7e"
CLASS_NAMES = ("empty", "blood", "cancer", "normal", "stroma", "other")
CLASS_TO_INDEX = {name: index for index, name in enumerate(CLASS_NAMES)}
TTA_VIEWS = ("identity", "horizontal_flip", "vertical_flip", "horizontal_vertical_flip")


def default_checkpoint_path() -> Path:
    return Path(__file__).resolve().parents[1] / "data/external/renal_texture_models" / CHECKPOINT_NAME


def verify_checkpoint(path: str | Path) -> dict[str, Any]:
    """Verify the official provider size and MD5, and compute a plain-file SHA256."""
    path = Path(path)
    md5, sha256 = hashlib.md5(), hashlib.sha256()
    size = 0
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            size += len(block)
            md5.update(block)
            sha256.update(block)
    if size != CHECKPOINT_BYTES or md5.hexdigest() != CHECKPOINT_MD5:
        raise ValueError(f"CTM checkpoint size/MD5 mismatch: bytes={size}, md5={md5.hexdigest()}")
    return {"checkpoint_path": str(path.resolve()), "checkpoint_bytes": size,
            "checkpoint_md5": md5.hexdigest(), "checkpoint_sha256": sha256.hexdigest(),
            "provider_size_md5_verified": True}


def download_checkpoint(path: str | Path | None = None) -> dict[str, Any]:
    """Fetch only the official checkpoint; verify before atomic installation.

    Existing destinations must already pass verification. An interrupted/invalid
    transfer is removed; arbitrary existing files are never replaced.
    """
    path = default_checkpoint_path() if path is None else Path(path)
    if path.exists():
        return {**verify_checkpoint(path), "download_url": CHECKPOINT_URL,
                "downloaded_this_call": False}
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, temporary_name = tempfile.mkstemp(prefix=f".{path.name}.", suffix=".part", dir=path.parent)
    temporary = Path(temporary_name)
    try:
        received = 0
        request = urllib.request.Request(CHECKPOINT_URL, headers={
            "User-Agent": "ccRCC-CTM-reproducibility/1.0", "Accept-Encoding": "identity"})
        with os.fdopen(fd, "wb") as output, urllib.request.urlopen(request, timeout=45) as response:
            while block := response.read(1024 * 1024):
                received += len(block)
                if received > CHECKPOINT_BYTES:
                    raise ValueError("CTM checkpoint response exceeds provider size")
                output.write(block)
        receipt = verify_checkpoint(temporary)
        # Hard-link installation refuses to overwrite a concurrently created file.
        try:
            os.link(temporary, path)
        except FileExistsError:
            verify_checkpoint(path)
        receipt["checkpoint_path"] = str(path.resolve())
        receipt.update(download_url=CHECKPOINT_URL, downloaded_this_call=True)
        receipt_path = path.with_suffix(path.suffix + ".receipt.json")
        receipt_path.write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
        return receipt
    finally:
        temporary.unlink(missing_ok=True)


class _BasicBlock(nn.Module):
    """Standard ResNet18 two-convolution residual block, torchvision-compatible keys."""
    expansion = 1

    def __init__(self, in_channels: int, channels: int, stride: int = 1):
        super().__init__()
        self.conv1 = nn.Conv2d(in_channels, channels, 3, stride, 1, bias=False)
        self.bn1 = nn.BatchNorm2d(channels)
        self.relu = nn.ReLU(inplace=True)
        self.conv2 = nn.Conv2d(channels, channels, 3, 1, 1, bias=False)
        self.bn2 = nn.BatchNorm2d(channels)
        self.downsample = None
        if stride != 1 or in_channels != channels:
            self.downsample = nn.Sequential(
                nn.Conv2d(in_channels, channels, 1, stride, bias=False),
                nn.BatchNorm2d(channels))
        self.stride = stride

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        residual = x if self.downsample is None else self.downsample(x)
        output = self.relu(self.bn1(self.conv1(x)))
        output = self.bn2(self.conv2(output))
        return self.relu(output + residual)


class CTMResNet18(nn.Module):
    """ResNet18 [2,2,2,2] with the authors' Linear512/ReLU/Linear6 head."""
    def __init__(self):
        super().__init__()
        self.conv1 = nn.Conv2d(3, 64, 7, 2, 3, bias=False)
        self.bn1 = nn.BatchNorm2d(64)
        self.relu = nn.ReLU(inplace=True)
        self.maxpool = nn.MaxPool2d(3, 2, 1)
        self.layer1 = nn.Sequential(_BasicBlock(64, 64), _BasicBlock(64, 64))
        self.layer2 = nn.Sequential(_BasicBlock(64, 128, 2), _BasicBlock(128, 128))
        self.layer3 = nn.Sequential(_BasicBlock(128, 256, 2), _BasicBlock(256, 256))
        self.layer4 = nn.Sequential(_BasicBlock(256, 512, 2), _BasicBlock(512, 512))
        self.avgpool = nn.AdaptiveAvgPool2d((1, 1))
        self.fc = nn.Sequential(nn.Linear(512, 512), nn.ReLU(), nn.Linear(512, 6))

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        x = self.maxpool(self.relu(self.bn1(self.conv1(x))))
        x = self.layer4(self.layer3(self.layer2(self.layer1(x))))
        return self.fc(torch.flatten(self.avgpool(x), 1))


def _device(value: str | torch.device) -> torch.device:
    value = str(value)
    if value == "auto":
        value = "mps" if torch.backends.mps.is_available() else "cpu"
    device = torch.device(value)
    if device.type not in {"cpu", "mps", "cuda"}:
        raise ValueError("Supported CTM devices are cpu, mps or cuda")
    if device.type == "mps" and not torch.backends.mps.is_available():
        raise ValueError("MPS was requested but is not available")
    if device.type == "cuda" and not torch.cuda.is_available():
        raise ValueError("CUDA was requested but is not available")
    return device


def _rgb_tiles(tiles: np.ndarray | Sequence[Image.Image]) -> np.ndarray:
    if isinstance(tiles, np.ndarray):
        result = tiles
    else:
        values = list(tiles)
        if any(not isinstance(tile, Image.Image) or tile.mode != "RGB" for tile in values):
            raise ValueError("PIL tiles must already be RGB; conversion belongs to the WSI reader")
        result = np.stack([np.asarray(tile) for tile in values]) if values else np.empty((0, 256, 256, 3), np.uint8)
    if result.dtype != np.uint8 or result.ndim != 4 or result.shape[1:] != (256, 256, 3):
        raise ValueError("CTM requires uint8 RGB tiles with shape [N, 256, 256, 3]; no implicit resizing")
    return result


def _entropy(probabilities: torch.Tensor) -> torch.Tensor:
    return -(probabilities * probabilities.clamp_min(torch.finfo(probabilities.dtype).tiny).log()).sum(-1)


@dataclass
class RenalTextureModel:
    model: nn.Module
    device: torch.device
    provenance: dict[str, Any]

    def predict_tiles(self, tiles: np.ndarray | Sequence[Image.Image], *,
                      batch_size: int = 32, tta: bool = True) -> dict[str, np.ndarray]:
        """Return raw identity logits plus uncalibrated softmax/TTA diagnostics.

        TTA averages four softmax distributions (identity/H/V/HV), not logits.
        Entropies/Jensen-Shannon disagreement are in nats. Vote disagreement is
        1 minus the modal argmax-vote fraction; all scores are uncalibrated.
        No model confidence threshold, tissue filtering or class reassignment is
        applied here. ``probabilities`` and ``predicted_class`` always refer to
        the raw identity view, including when TTA is enabled.
        """
        if not isinstance(batch_size, int) or isinstance(batch_size, bool) or batch_size <= 0:
            raise ValueError("batch_size must be a positive integer")
        images = _rgb_tiles(tiles)
        n, views = len(images), (len(TTA_VIEWS) if tta else 1)
        logits_out = np.empty((n, 6), dtype=np.float32)
        probabilities_out = np.empty((n, views, 6), dtype=np.float32)
        self.model.eval()
        with torch.inference_mode():
            for start in range(0, n, batch_size):
                # Contiguous CHW protects negative-stride/readonly source arrays.
                array = np.array(images[start:start + batch_size].transpose(0, 3, 1, 2), copy=True, order="C")
                batch = torch.from_numpy(array).to(self.device, dtype=torch.float32).div_(255.0)
                for view, dimensions in enumerate(((), (-1,), (-2,), (-2, -1))[:views]):
                    transformed = torch.flip(batch, dimensions) if dimensions else batch
                    logits = self.model(transformed)
                    if logits.shape != (len(batch), 6) or not torch.isfinite(logits).all():
                        raise ValueError("CTM must return finite logits with shape [N, 6]")
                    end = start + len(batch)
                    if view == 0:
                        logits_out[start:end] = logits.float().cpu().numpy()
                    probabilities_out[start:end, view] = logits.float().softmax(-1).cpu().numpy()
        # Compute summaries on CPU, preserving individual view distributions.
        probabilities = torch.from_numpy(probabilities_out)
        means = probabilities.mean(1)
        entropy_each = _entropy(probabilities)
        predictive_entropy = _entropy(means)
        expected_entropy = entropy_each.mean(1)
        votes = probabilities.argmax(-1)
        vote_counts = torch.nn.functional.one_hot(votes, 6).sum(1)
        return {
            "logits": logits_out, "probabilities": probabilities_out[:, 0],
            "predicted_class": probabilities_out[:, 0].argmax(-1),
            "entropy": entropy_each[:, 0].numpy(),
            "tta_probabilities": probabilities_out, "tta_mean_probabilities": means.numpy(),
            "tta_predicted_class": means.argmax(-1).numpy(),
            "tta_predictive_entropy": predictive_entropy.numpy(),
            "tta_expected_entropy": expected_entropy.numpy(),
            "tta_js_disagreement": (predictive_entropy - expected_entropy).clamp_min(0).numpy(),
            "tta_vote_disagreement": (1 - vote_counts.max(-1).values.float() / views).numpy(),
        }


def load_texture_model(checkpoint_path: str | Path | None = None, *,
                       device: str | torch.device = "cpu") -> RenalTextureModel:
    """Load verified tensor-only official weights with strict architecture checks.

    This function never downloads weights or retries with unsafe pickle loading.
    An unsupported serialization format must be investigated explicitly.
    """
    path = default_checkpoint_path() if checkpoint_path is None else Path(checkpoint_path)
    receipt = verify_checkpoint(path)
    try:
        state = torch.load(path, map_location="cpu", weights_only=True)
    except Exception as error:
        raise RuntimeError("Safe tensor-only CTM checkpoint loading failed; unsafe pickle fallback is disabled") from error
    if not isinstance(state, Mapping) or not all(isinstance(k, str) and isinstance(v, torch.Tensor)
                                                for k, v in state.items()):
        raise ValueError("CTM checkpoint must be a tensor-only state_dict")
    if any(not torch.isfinite(value).all() for value in state.values()):
        raise ValueError("CTM checkpoint contains non-finite tensors")
    model = CTMResNet18()
    model.load_state_dict(state, strict=True)
    selected_device = _device(device)
    model.to(selected_device).eval()
    provenance = {
        **receipt, "model_name": "Brummer_2023_CTM_ResNet18_texture",
        "source_repository": SOURCE_URL, "source_commit": SOURCE_COMMIT,
        "source_paper_doi": "10.1038/s41416-023-02329-4",
        "weights_url": CHECKPOINT_URL, "weights_data_license": "CC-BY-4.0",
        "authors_code_license": "MIT", "class_names": list(CLASS_NAMES),
        "class_to_index": dict(CLASS_TO_INDEX),
        "architecture": "ResNet18_BasicBlock_[2,2,2,2]_Linear512_ReLU_Linear6",
        "input": "RGB_uint8_256x256_to_float32_divide_255_only",
        "physical_scale_handling": "caller_must_check_and_record_MPP_no_resampling_in_model",
        "authors_cancer_bias_postprocessing_applied": False,
        "tta_views": list(TTA_VIEWS), "tta_is_added_method": True,
        "uncertainty_status": "uncalibrated_softmax_entropy_HV_disagreement_not_error_probability",
        "tcga_annotation_source_overlap": "499_of_510_project_cases_fitted_split_unknown",
        "measurement_limit": "tile_texture_classes_not_benign_PT_or_cellular_tumor_purity",
        "torch_version": torch.__version__, "python_version": platform.python_version(),
        "device": str(selected_device), "safe_weights_only_loading": True,
    }
    return RenalTextureModel(model, selected_device, provenance)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--download", action="store_true", help="Download and verify the official 45.9MB checkpoint")
    parser.add_argument("--checkpoint", type=Path, default=default_checkpoint_path())
    parser.add_argument("--device", default="cpu")
    args = parser.parse_args()
    if args.download:
        download_checkpoint(args.checkpoint)
    loaded = load_texture_model(args.checkpoint, device=args.device)
    print(json.dumps(loaded.provenance, indent=2))


if __name__ == "__main__":
    main()
