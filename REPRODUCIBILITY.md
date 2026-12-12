# Воспроизведение измерений по данным HILO

## Сборка рукописи

В корне проекта выполните `tectonic article.tex`. Входные данные эксперимента для сборки не нужны. Готовые рисунки находятся в `figures`, строки таблиц 2–5 — в `tables`. Таблица 1 набрана в статье по `frozen/geometry/verified_plan/screening_all.csv` с округлением рёбер ограничивающего параллелепипеда скана до миллиметра. Эталоны измерений учитывают позу в сцене.

## Данные и версии

- [Набор HILO](https://zenodo.org/records/15263380), X. Song, M. Li, S. Banerjee, N. K. Banerjee, DOI 10.5281/zenodo.15263380, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Исходную съёмку выполнили создатели HILO.
- [Выпуск v1.3](https://github.com/Vladislavgt/tof-pointcloud-article/releases/tag/hilo-article-v1.3) · [статья в PDF](https://github.com/Vladislavgt/tof-pointcloud-article/releases/download/hilo-article-v1.3/HILO_article_final.pdf) · [контрольные суммы SHA-256](https://github.com/Vladislavgt/tof-pointcloud-article/releases/download/hilo-article-v1.3/SHA256SUMS.txt).
- [Срез исходных файлов](https://github.com/Vladislavgt/tof-pointcloud-article/releases/download/hilo-article-v1.3/HILO_extended_inputs.zip) содержит RGB, глубину, калибровку, позы, преобразования и сканы для 100 наблюдений. Метка DATA ниже означает каталог HILO_Dataset с HILO_Scenes и HILO_Objects. Полный HILO скачивать не требуется.
- [Экспериментальная выборка и код v1.3](https://github.com/Vladislavgt/tof-pointcloud-article/releases/download/hilo-article-v1.3/HILO_publication_reproduction_audited.zip) содержат контуры, маски, журналы, карточки, манифесты и сводки. Распакуйте архив в REPRO. Измерения, протокол и разметка сохранены из v1.2. В v1.3 обновлено оформление таблиц и добавлен файл relative_medians.csv.
- [Отдельные сводки FN](https://github.com/Vladislavgt/tof-pointcloud-article/releases/download/hilo-article-v1.3/HILO_FN_tables.zip) дублируют CSV из `REPRO/fn_length`.

Все команды ниже выполняются из корня проекта. Подставьте вместо имён каталогов фактические пути. Для повторения использовался Python 3.14.3. В отдельном окружении выполните `python -m pip install -r experiment/requirements.txt`. Для установки без сети добавьте `--no-index --find-links WHEELS` и укажите папку с заранее подготовленными пакетами.

## Проверка таблиц без пересчёта измерений

Распакуйте `REPRO/HILO_diagnostics.zip` в CHECKS, а `REPRO/HILO_followup_high_FP_and_geometry.zip` в CHECKS/followup. В CHECKS должны находиться CSV, включая 02_03_04_error_summary.csv. Эти команды запишут результаты в отдельный каталог OUT.

    python -B analysis/build_review_tables.py --results REPRO/frozen/final --diagnostics CHECKS --sor REPRO --out OUT/tables --percentages OUT/relative_medians.csv --panel CHECKS/followup/constant_2pct_panel_all_levels.csv
    python -B analysis/build_fn_length_tables.py --results REPRO/frozen/final --out OUT/fn_length --tex-out OUT/tables

Сравните четыре файла в OUT/tables с `tables`. В таблицах 2 и 4 приведены медиана и диапазон по предметам. Для таблицы 5 разность модулей ошибок длины вычисляется внутри пары «край минус внутренняя область», затем берутся медианы по повторам, наблюдениям и физическим объектам. CSV в OUT/fn_length охватывают все три уровня FN.

В исторических файлах hull означает оси сторон прямоугольника, pca — главные оси, full — полный размах, q01_q99 — интервал между 1-м и 99-м процентилями, sor_full — размах после статистического удаления выбросов. M2 и M3 означают наибольшую абсолютную погрешность по двум горизонтальным и по всем трём габаритам соответственно.

В relative_medians.csv изменение равно 100 × (B − A) / A. Поля reference_median_mm и method_median_mm содержат агрегированные медианы A и B до округления. Для девяти объектов сравниваются методы при одних и тех же осях и сценарии. Для обрезки сопоставлены 0,5 и 2,5 % с каждого края. Две строки fp_far_common_panel относятся к одинаковым десяти наблюдениям трёх объектов. В них для квантилей в осях прямоугольника сравниваются высоты фона при 2 % FP и уровни 1 и 2 % FP на высоте 15–40 мм. Знаковые контрасты в проценты не переводятся.

## Код измерений и повтор серии

В `experiment` находятся исходные модули и конфигурации из `frozen/HILO_pipeline`. Скрипт reproduce_main.py принимает путь к историческим результатам через --results. Для просмотра параметров достаточно `python -B experiment/reproduce_main.py --help`. Следующая команда выполняет полный повтор только при явном запуске. Укажите новый каталог MAIN_OUT вне исходных данных и сохранённых результатов.

    python -B experiment/reproduce_main.py --data DATA --results REPRO/frozen/final --out MAIN_OUT

Скрипт сверяет суммы, берёт подтверждённые контуры из annotation_snapshot и создаёт копии в новом каталоге. Он проверяет 37 072 строки оценок, 23 520 парных сравнений и маски. Сводка записывается в MAIN_OUT/replay_verification.json. Актуальный манифест — observations_current.csv. Идентификатор составлен из предмета, сцены и кадра. Подробности диагностики, проверки фильтрации, отбора и технических исключений F006 приведены в REPRO/REPRODUCIBILITY.md. В комплекте сохранены результаты отбора 236 сканов. Входной срез содержит только модели для измерений.

Поле seconds_from_card измеряет время от формирования карточки до утверждения. Карточки создавались партиями, интервалы пересекаются. Сумма интервалов не измеряет время ручной разметки.

Для отдельного повтора фильтрации на базовых масках предварительно создайте пустой каталог SOR_OUT. Используйте конфигурацию из распакованного архива диагностики.

    python -B experiment/sor_clean.py --results REPRO/frozen/final --pipeline experiment --data DATA --sor-config CHECKS/diagnostic_config.json --out SOR_OUT

## Рисунки

Для рис. 2 и 3 использовано наблюдение `C225__scene_03_s0_c1__arc0_image7`. В базовом облаке 8 143 точки. На рис. 3 доля ошибок 1 %, изменена 81 точка, начальное значение генератора 0. Повторное построение рисунков записывает PDF в figures. При необходимости используйте копию проекта.

    tectonic -o figures analysis/experiment_protocol.tex
    python -B analysis/build_observation_figure.py --data DATA --results REPRO/frozen/final --pipeline experiment --output figures/observed_cloud.pdf
    python -B analysis/build_spatial_scenarios.py --data DATA --results REPRO/frozen/final --pipeline experiment
