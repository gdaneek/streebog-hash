# Хеш-функция Стрибог (ГОСТ 34.11-2012)


[![ГОСТ 34.11-2012](https://img.shields.io/badge/%D0%93%D0%9E%D0%A1%D0%A2-34.11--2012-345DFF?style=flat&labelColor=333a41)](https://meganorm.ru/Data2/1/4293788/4293788459.pdf)
![C++20](https://img.shields.io/badge/Code-C++20-8E54E9?style=flat&labelColor=333a41)
![Google Code Style](https://img.shields.io/badge/Style-Google-7A3DE1?style=flat&labelColor=333a41)
[![Benchmark](https://img.shields.io/badge/Benchmark-race-3BBE72?style=flat&labelColor=333a41)](docs/benchmarks.md)
<br>
[![Tests](https://github.com/gdaneek/streebog-hash/actions/workflows/ci.yml/badge.svg?)](https://github.com/gdaneek/streebog-hash/actions/workflows/ci.yml)
[![Deploy Pages](https://github.com/gdaneek/streebog-hash/actions/workflows/pages.yml/badge.svg?)](https://github.com/gdaneek/streebog-hash/actions/workflows/pages.yml)
[![GitHub license](https://img.shields.io/badge/License-MIT-3CB6C8?style=flat&labelColor=333a41)](https://github.com/gdaneek/streebog-hash/blob/master/LICENSE)



[**Высокопроизводительная**](docs/benchmarks.md#end) реализация хеш-функции **Стрибог** согласно российским криптографическим стандартам ГОСТ 34.11-2012 (ГОСТ 34.11-2018).

---

## ⚙️ Установка

1. Клонируйте репозиторий:
```bash
git clone https://github.com/gdaneek/streebog-hash.git
cd streebog-hash
```

2. Сборка проекта с помощью CMake:
```bash
mkdir build
cd build
cmake ..
cmake --build .
```

## 📦 Результаты сборки

После сборки вы получите следующие компоненты:

- 🔹 `stbg512` — утилита для вычисления 512-битного хеша
- 🔹 `stbg256` — утилита для вычисления 256-битного хеша
- 🔹 `stbg` — универсальная утилита для обоих режимов (256/512)
- 📚 `libstreebog.a` — статическая библиотека
- 🧪 Тесты — основаны на официальных примерах из стандарта

## 🧑‍💻 Документация разработчика

Документация находится в папке [`docs/code`](docs/code) или может быть сгенерирована с помощью **Doxygen** или **Sphinx**:

```bash
cd docs
doxygen

```

## 📊 Бенчмарки

См. файл [`docs/benchmarks.md`](docs/benchmarks.md) для подробных результатов производительности.

## 🔧 Продвинутые настройки

- ✅ Для упрощения работы с функцией как с STL-контейнером доступны специальные обёртки. Включаются с помощью макроса:

```cpp
#define STREEBOG_ENABLE_WRAPPERS
```

---

## 📄 Лицензия

Проект распространяется под лицензией **MIT**. Подробнее см. в [LICENSE](LICENSE).
