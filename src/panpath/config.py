"""配置加载工具：统一读取 configs 下的 YAML，避免硬编码路径。"""
from __future__ import annotations

from pathlib import Path
from typing import Any

import yaml

PROJECT_ROOT = Path(__file__).resolve().parents[2]
CONFIG_DIR = PROJECT_ROOT / "configs"


def load_yaml(name: str) -> dict[str, Any]:
    """加载 configs 目录下的 yaml 文件（不含扩展名也可）。"""
    path = CONFIG_DIR / (name if name.endswith(".yaml") else f"{name}.yaml")
    with open(path, "r", encoding="utf-8") as fh:
        return yaml.safe_load(fh)


def load_config() -> dict[str, Any]:
    """加载主配置 config.yaml。"""
    return load_yaml("config")


def resolve_path(relative: str) -> Path:
    """把配置中的相对路径解析为项目内绝对路径。"""
    return (PROJECT_ROOT / relative).resolve()
