Быстрый старт
=============

📦 Установка
------------

Склонируйте репозиторий:

.. code:: bash

   git clone https://github.com/gdaneek/streebog-hash.git

Соберите проект, используя CMake:

.. code:: bash

   mkdir build
   cmake -S . -B build
   cmake --build build

После сборки, исполняемые файлы будут расположены в ``build/``.

🛠️Использование
----------------

Use files named ``stbg<mode>`` (where ``<mode>`` = ``256`` or ``512``) to compute the hash:

.. code:: bash

   stbg256 file.txt

This command computes the Streebog hash of ``file.txt`` using the 256-bit mode.
