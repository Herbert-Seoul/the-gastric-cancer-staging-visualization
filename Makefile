.PHONY: install test lint typecheck figures clean all

install:
	pip install -r requirements.txt
	pre-commit install

test:
	python -m pytest tests/ -v --cov=staging_visualization --cov-report=term-missing

lint:
	flake8 staging_visualization/ tests/
	black --check staging_visualization/ tests/
	isort --check-only staging_visualization/ tests/

typecheck:
	python -m mypy --config-file mypy.ini

figures:
	python -m staging_visualization --output-dir figures/ --rmst-months 60

clean:
	rm -rf __pycache__ .pytest_cache .mypy_cache .coverage htmlcov/
	find . -type d -name "__pycache__" -exec rm -rf {} +

all: lint typecheck test
