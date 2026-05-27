.PHONY: setup pipeline dashboard clean

setup:
	pip install -r requirements.txt

pipeline:
	python load_data.py
	python init_analyze.py

## dashboard (http://127.0.0.1:8050)
dashboard:
	python dashboard.py
	
clean:
	rm -f immune_data.db \
	      output_part2_cell_frequencies.csv \
	      output_part3_stats.csv \
	      output_part3_boxplot.png \
	      output_part4_report.txt \
	      output_part4_samples_per_project.csv \
	      output_part4_responders.csv \
	      output_part4_sex.csv