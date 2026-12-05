# Воспроизводимость статьи HILO

## Сборка

Главный файл — article.tex. Для сборки из корня репозитория выполните:

    tectonic -o build article.tex

Сначала создайте каталог build. В Overleaf загрузите полный ZIP исходников репозитория и выберите XeLaTeX. Команда make dist из оригинального шаблона предназначена для заготовки. Workflow Build собирает рукопись и эталонный пример МИСИС при push и открытии или обновлении pull request.

## Материалы

- [Исходный HILO, DOI 10.5281/zenodo.15263380](https://zenodo.org/records/15263380). Набор опубликован на условиях [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
- [HILO_extended_inputs.zip](https://github.com/Vladislavgt/tof-pointcloud-article/releases/download/hilo-article-v1.2/HILO_extended_inputs.zip) — использованный срез RGB-D, параметров камер, поз, пространственных преобразований и эталонных моделей.
- [HILO_publication_reproduction_audited.zip](https://github.com/Vladislavgt/tof-pointcloud-article/releases/download/hilo-article-v1.2/HILO_publication_reproduction_audited.zip) — манифест наблюдений, маски, карточки контроля разметки, сохранённые оценки, дополнительные таблицы FN, скрипты и инструкции офлайн-повтора.
- [HILO_FN_tables.zip](https://github.com/Vladislavgt/tof-pointcloud-article/releases/download/hilo-article-v1.2/HILO_FN_tables.zip) — те же таблицы FN отдельным архивом.
- [HILO_article_final.pdf](https://github.com/Vladislavgt/tof-pointcloud-article/releases/download/hilo-article-v1.2/HILO_article_final.pdf) — PDF статьи. [SHA256SUMS.txt](https://github.com/Vladislavgt/tof-pointcloud-article/releases/download/hilo-article-v1.2/SHA256SUMS.txt) содержит контрольные суммы файлов релиза.

Инструкция повторного расчёта находится в REPRODUCIBILITY.md внутри архива воспроизведения. Поле seconds_from_card в журнале измеряет интервал от формирования карточки до её утверждения. Карточки формировались пакетами, поэтому интервалы пересекаются. Их сумма не является продолжительностью ручной разметки.

## Исходники таблиц и рисунков

Три готовых рисунка находятся в figures. Их строят из материалов HILO скрипты analysis/build_observation_figure.py, analysis/build_spatial_scenarios.py и схема analysis/experiment_protocol.tex. Команды и расположение файлов описаны в комплекте воспроизведения. Скрипт analysis/build_review_tables.py формирует таблицы II–IV из сохранённых CSV.

Обозначение P с нижним индексом в рукописи означает процентиль. В исторических CSV и скриптах сохранены исходные идентификаторы. Например, q01_q99 соответствует интервалу P₁–P₉₉, M2 — максимальной абсолютной погрешности по длине и ширине, M3 — по трём габаритам.

## Дополнение по FN в версии hilo-article-v1.2

Таблица V строится из CSV опубликованного комплекта. Распакуйте комплект в REPRO, затем из корня исходников статьи выполните:

    python -B analysis/build_fn_length_tables.py --results REPRO/frozen/final --out FN_OUT --tex-out tables

В FN_OUT сохраняются три CSV для 0,5, 1 и 2 % FN с результатами по наблюдениям, физическим объектам и по всей строгой выборке. Положительный парный контраст абсолютной погрешности означает, что при краевом удалении она больше. Сначала вычисляется разность модулей для каждой пары. Далее берутся медианы по повторам, наблюдениям и физическим объектам.

Рис. 2 пересобирается из распакованного среза DATA и тех же архивных наблюдений:

    python -B analysis/build_observation_figure.py --data DATA --results REPRO/frozen/final --pipeline REPRO/frozen/HILO_pipeline --output figures/observed_cloud.pdf
