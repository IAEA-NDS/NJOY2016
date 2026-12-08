@ECHO OFF
REM Build the NJOY2016-IAEA/NDS manual with pandoc (DLA, IAEA, 5 Dec 2026)
REM Appendices: A output formats, B ERRORR examples, C input instructions (always last)
cd /d "%~dp0"
pandoc --resource-path=md md\00_front.md md\01_intro.md md\02_reconr.md md\03_broadr.md md\04_heatr.md md\05_thermr.md md\06_groupr.md md\07_gaminr.md md\08_errorr.md md\09_covr.md md\10_matxsr.md md\11_acer.md md\12_purr.md md\13_gaspr.md md\14_moder.md md\15_others.md md\90_appA.md md\91_appB.md md\93_appC.md md\99_refs.md -o NJOY2016-IAEA-NDS_manual.docx --reference-doc=ref_manual.docx --toc --toc-depth=2 -M toc-title="Contents"
pandoc --resource-path=md md\00_front.md md\01_intro.md md\02_reconr.md md\03_broadr.md md\04_heatr.md md\05_thermr.md md\06_groupr.md md\07_gaminr.md md\08_errorr.md md\09_covr.md md\10_matxsr.md md\11_acer.md md\12_purr.md md\13_gaspr.md md\14_moder.md md\15_others.md md\90_appA.md md\91_appB.md md\93_appC.md md\99_refs.md -o NJOY2016-IAEA-NDS_manual.pdf --pdf-engine=xelatex -H hdr.tex -V mainfont="DejaVu Sans" -V monofont="DejaVu Sans Mono" -V papersize=a4 -V geometry:margin=2.2cm --toc --toc-depth=2 -M toc-title="Contents"
