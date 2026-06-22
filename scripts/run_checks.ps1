# Run all quality checks
Write-Host "Running linting..." -ForegroundColor Cyan
python -m flake8 staging_visualization/ tests/

Write-Host "Running type checking..." -ForegroundColor Cyan
python -m mypy --config-file mypy.ini

Write-Host "Running tests..." -ForegroundColor Cyan
python -m pytest tests/ -v --cov=staging_visualization

Write-Host "All checks completed!" -ForegroundColor Green
