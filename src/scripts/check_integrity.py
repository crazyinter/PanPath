"""批量检测 data/01_raw/genomes 下所有 gz 压缩文件的完整性。

用 Python gzip 完整读取，能可靠识别截断文件（drvfs 上命令行 gzip -t 不可靠）。
"""
from __future__ import annotations

import gzip
from pathlib import Path

GENOME_DIR = (
    Path(__file__).resolve().parents[2] / "data" / "01_raw" / "genomes"
)


def main() -> None:
    bad: list[Path] = []
    total = 0
    for gz_path in sorted(GENOME_DIR.glob("**/*.gz")):
        total += 1
        try:
            with gzip.open(gz_path, "rb") as fh:
                while fh.read(1 << 20):
                    pass
        except (EOFError, gzip.BadGzipFile, OSError) as exc:
            bad.append(gz_path)
            print(f"损坏: {gz_path.name} ({type(exc).__name__})")

    print("=" * 50)
    print(f"检测文件总数: {total}；损坏数: {len(bad)}")
    if bad:
        print("损坏文件清单:")
        for p in bad:
            print(p)


if __name__ == "__main__":
    main()
