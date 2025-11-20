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

Используйте файлы ``stbg<mode>`` (где ``<mode>`` = ``256`` или ``512``) для вычисления хеша:

.. code:: bash

   stbg256 file.txt

Эта команда вычисляет хеш файла ``file.txt`` используя 256-битный режим.
