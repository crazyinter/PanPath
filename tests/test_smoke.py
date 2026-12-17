"""冒烟测试：验证包可导入、配置可加载。"""
import panpath
from panpath.config import load_config, resolve_path, PROJECT_ROOT


def test_version():
    assert isinstance(panpath.__version__, str)


def test_config_loads():
    cfg = load_config()
    assert cfg["project"]["name"] == "PanPath"
    assert "paths" in cfg


def test_resolve_path():
    p = resolve_path("configs/config.yaml")
    assert p.exists()
    assert PROJECT_ROOT.exists()
