"""Общие фикстуры Pytest для всех заданий."""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path
from types import ModuleType

import pytest

PROJECT_ROOT = Path(__file__).resolve().parents[1]
CRYPTO_TASKS_DIR = PROJECT_ROOT / "crypto_tasks"
DATA_DIR = PROJECT_ROOT / "data"

TASK_FILES: dict[int, str] = {
    1: "1_modular_arithmetic.py",
    2: "2_cryptanalysis.py",
    3: "3_discrete_log.py",
    4: "4_quadratic_equations.py",
    5: "5_miller_rabin.py",
    6: "6_berlekamp_massey.py",
    7: "7_aes.py",
    8: "8_hashing.py",
    9: "9_signatures.py",
    10: "10_aes_cbc.py",
    11: "11_rc4.py",
}


def _load_module_from_path(path: Path, module_name: str) -> ModuleType:
    """Загружает модуль по пути (имена файлов заданий начинаются с цифры)."""
    spec = importlib.util.spec_from_file_location(module_name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"Не удалось загрузить модуль из {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[module_name] = module
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="session")
def project_root() -> Path:
    """Корень репозитория (session scope: один путь на весь прогон)."""
    return PROJECT_ROOT


@pytest.fixture(scope="session")
def data_dir() -> Path:
    """Каталог с внешними данными заданий."""
    return DATA_DIR


@pytest.fixture(scope="session")
def task_loader():
    """Загружает и кэширует модули заданий на время всей сессии.

    Возвращает функцию load(number: int) -> ModuleType.
    """
    cache: dict[int, ModuleType] = {}

    def load(number: int) -> ModuleType:
        if number not in TASK_FILES:
            raise KeyError(f"Неизвестный номер задания: {number}")
        if number not in cache:
            filename = TASK_FILES[number]
            cache[number] = _load_module_from_path(
                CRYPTO_TASKS_DIR / filename,
                f"crypto_tests_task_{number:02d}",
            )
        return cache[number]

    return load


@pytest.fixture(scope="session")
def json_data(data_dir: Path):
    """Читает JSON из data/ с кэшированием в пределах сессии."""
    cache: dict[str, object] = {}

    def load(relative_path: str):
        if relative_path not in cache:
            path = data_dir / relative_path
            cache[relative_path] = json.loads(path.read_text(encoding="utf-8"))
        return cache[relative_path]

    return load


@pytest.fixture(scope="session")
def text_data(data_dir: Path):
    """Читает текстовый файл из data/ (UTF-8 или явно заданная кодировка)."""

    def load(relative_path: str, encoding: str = "utf-8") -> str:
        return (data_dir / relative_path).read_text(encoding=encoding)

    return load
