# Contributing

Thank you for your interest in contributing to this project.

## How to Contribute

1. **Fork** the repository
2. **Create a branch** for your feature or fix (`git checkout -b feature/your-feature`)
3. **Commit** your changes with descriptive messages
4. **Push** to your fork and submit a **Pull Request**

## Reporting Issues

Please use [GitHub Issues](https://github.com/Yuyutsu01/HSV-CNS-Interactome/issues) to report bugs or suggest improvements. Include:

- A clear description of the issue
- Steps to reproduce (if applicable)
- Expected vs. actual behavior
- Python/library versions

## Development Setup

```bash
git clone https://github.com/Yuyutsu01/HSV-CNS-Interactome.git
cd HSV-CNS-Interactome
pip install -r requirements.txt
python run_all.py --check   # Verify existing outputs
```

## Code Standards

- Python 3.11+
- Follow existing code style
- Include docstrings for new functions
- All stochastic procedures must use `seed=42` for reproducibility

## Adding New Analyses

If extending the pipeline with a new phase:

1. Create a `phaseN/` directory with a main script
2. Store outputs in `phaseN/results/` and plots in `phaseN/plots/`
3. Add the phase to `run_all.py`
4. Update `methods-protocol.md`
