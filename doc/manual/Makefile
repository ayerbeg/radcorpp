# radcor++ manual.  Run from this directory (doc/manual), after building radcor in ../../build.
#   make                  build radcor_manual.pdf from the committed figures (needs pdflatex)
#   make figures          regenerate the E94-010 runs (data/, not committed) and every figure except the recipe ones
#   make recipe-figures   rerun the recipe example (examples/recipe, ~10 min on 8 cores) and copy its figures
#   make esinterp-figure  rerun the beam-energy interpolation study (scripts/esinterp.py, ~5 min)
#   make install          copy the PDF to ../radcor_manual.pdf (the copy distributed with the code)
SUITE := ../..
REC   := $(SUITE)/examples/recipe
RUN   := $(CURDIR)/data/recipe

radcor_manual.pdf: main.tex chapters/*.tex figures/* ../logo/radcorpp_logo.png
	pdflatex -interaction=nonstopmode -halt-on-error -jobname=radcor_manual main.tex >/dev/null
	pdflatex -interaction=nonstopmode -halt-on-error -jobname=radcor_manual main.tex >/dev/null
	pdflatex -interaction=nonstopmode -halt-on-error -jobname=radcor_manual main.tex | grep -E "Warning|Output" || true

figures:
	scripts/make_runs.sh && scripts/run_mini.sh && python3 scripts/make_plots.py

recipe-figures:
	mkdir -p $(RUN)
	cd $(SUITE) && python3 examples/recipe/recipe.py examples/recipe/data_one_energy.csv $(RUN)/one
	cd $(SUITE) && python3 examples/recipe/recipe.py examples/recipe/data_three_energies.csv $(RUN)/three
	cd $(SUITE) && python3 examples/recipe/compare_truth.py $(RUN)/one $(RUN)/three $(RUN)/truth
	cp $(RUN)/one/step1_coverage.pdf    figures/recipe_step1.pdf
	cp $(RUN)/one/step4_tuning.pdf      figures/recipe_step4.pdf
	cp $(RUN)/one/step6_input.pdf       figures/recipe_step6.pdf
	cp $(RUN)/one/step7_result.pdf      figures/recipe_step7.pdf
	cp $(RUN)/one/step8_systematics.pdf figures/recipe_step8.pdf
	cp $(RUN)/truth/truth_check.pdf     figures/recipe_truth.pdf

esinterp-figure:
	python3 scripts/esinterp.py data/esinterp | tee data/esinterp/summary.txt
	cp data/esinterp/esinterp.pdf figures/esinterp.pdf

install: radcor_manual.pdf
	cp radcor_manual.pdf ../radcor_manual.pdf

clean:
	rm -f radcor_manual.{aux,log,toc,lof,out}
.PHONY: figures recipe-figures esinterp-figure install clean
