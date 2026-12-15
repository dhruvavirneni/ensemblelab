# experiments/ccs_convergence/runlog.py
from datetime import date
from pathlib import Path
import shutil, subprocess, yaml

def start_run(tag, config_path, root="runs"):
    """Create runs/<date>_<tag>/ with a config copy and git commit hash."""
    run = Path(root) / f"{date.today()}_{tag}"
    (run / "figures").mkdir(parents=True, exist_ok=True)
    shutil.copy(config_path, run / "config.yaml")
    commit = subprocess.run(["git", "rev-parse", "--short", "HEAD"],
                            capture_output=True, text=True).stdout.strip()
    (run / "notes.md").write_text(f"# {run.name}\ncommit: {commit}\n\n")
    return run

def save_fig(fig, run, name, question):
    """Save PNG + PDF and log the question the figure answers."""
    for ext in ("png", "pdf"):
        fig.savefig(run / "figures" / f"{name}.{ext}", dpi=150, bbox_inches="tight")
    with open(run / "notes.md", "a") as f:
        f.write(f"- **{name}**: {question}\n")