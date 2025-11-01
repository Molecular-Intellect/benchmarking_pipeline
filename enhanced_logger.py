#!/usr/bin/env python3
"""
Enhanced logging system for MI-V1 Pipeline
Provides rich console output with progress tracking and detailed metrics
"""

import logging
import time
from datetime import datetime
from typing import Dict, Optional, Any
import sys

# Try to import rich for enhanced output, fallback to standard if not available
try:
    from rich.console import Console
    from rich.logging import RichHandler
    from rich.table import Table
    from rich.progress import Progress, SpinnerColumn, TextColumn, BarColumn, TimeElapsedColumn
    from rich.panel import Panel
    from rich.layout import Layout
    from rich.live import Live
    from rich.text import Text
    from rich import print as rprint
    RICH_AVAILABLE = True
except ImportError:
    RICH_AVAILABLE = False
    print("Note: Install 'rich' for enhanced console output: pip install rich")


class PipelineLogger:
    """Enhanced logger for MI-V1 pipeline with rich console output"""

    def __init__(self, verbose: bool = True, use_rich: bool = True):
        self.verbose = verbose
        self.use_rich = use_rich and RICH_AVAILABLE
        self.start_time = time.time()
        self.box_times = {}
        self.metrics = {}

        if self.use_rich:
            self.console = Console()
            self._setup_rich_logging()
        else:
            self._setup_standard_logging()

    def _setup_rich_logging(self):
        """Configure rich logging handler"""
        logging.basicConfig(
            level="DEBUG" if self.verbose else "INFO",
            format="%(message)s",
            handlers=[
                RichHandler(
                    console=self.console,
                    show_time=True,
                    show_path=False,
                    markup=True,
                    rich_tracebacks=True
                )
            ]
        )
        self.logger = logging.getLogger("MI-V1")

    def _setup_standard_logging(self):
        """Configure standard logging handler"""
        logging.basicConfig(
            level=logging.DEBUG if self.verbose else logging.INFO,
            format='%(asctime)s - %(name)s - %(levelname)s - %(message)s',
            handlers=[
                logging.StreamHandler(sys.stdout),
                logging.FileHandler('pipeline_detailed.log')
            ]
        )
        self.logger = logging.getLogger("MI-V1")

    def pipeline_start(self, user_input: str):
        """Log pipeline start with banner"""
        if self.use_rich:
            self.console.rule("[bold blue]MI-V1 ANTIBODY DESIGN PLATFORM[/bold blue]", style="blue")
            self.console.print(Panel.fit(
                f"[cyan]Request:[/cyan] {user_input}\n"
                f"[cyan]Started:[/cyan] {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n"
                f"[cyan]Mode:[/cyan] {'Verbose' if self.verbose else 'Standard'}",
                title="Pipeline Initialization",
                border_style="blue"
            ))
        else:
            self.logger.info("="*70)
            self.logger.info("MI-V1 ANTIBODY DESIGN PLATFORM")
            self.logger.info(f"Request: {user_input}")
            self.logger.info(f"Started: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
            self.logger.info("="*70)

    def box_start(self, box_id: str, box_name: str, description: str):
        """Log box execution start"""
        self.box_times[box_id] = time.time()

        if self.use_rich:
            self.console.print()  # Add blank line before
            self.console.rule(f"[bold cyan]{box_id}: {box_name}[/bold cyan]", style="cyan")
            self.console.print(f"[dim]{description}[/dim]")
        else:
            self.logger.info(f"\n{'='*50}")
            self.logger.info(f"{box_id}: {box_name}")
            self.logger.info(description)

    def box_progress(self, message: str, current: Optional[int] = None,
                    total: Optional[int] = None, status: str = "info"):
        """Log progress within a box"""
        if self.use_rich:
            # Color code by status
            colors = {
                "info": "blue",
                "success": "green",
                "warning": "yellow",
                "error": "red"
            }
            color = colors.get(status, "white")

            if current and total:
                progress_text = f"[{color}]  [{current}/{total}][/{color}]"
                self.console.print(f"{progress_text} {message}")
            else:
                icon = {"info": "→", "success": "✓", "warning": "⚠", "error": "✗"}.get(status, "•")
                self.console.print(f"  [{color}]{icon}[/{color}] {message}")
        else:
            if current and total:
                self.logger.info(f"  [{current}/{total}] {message}")
            else:
                self.logger.info(f"  {message}")

    def box_metric(self, key: str, value: Any, unit: str = ""):
        """Log a metric for the current box"""
        metric_str = f"{value}{unit}" if unit else str(value)
        self.metrics[key] = metric_str

        if self.use_rich:
            self.console.print(f"    [dim cyan]{key}:[/dim cyan] [bold]{metric_str}[/bold]")
        else:
            self.logger.info(f"    {key}: {metric_str}")

    def box_complete(self, box_id: str, success: bool = True,
                    metrics: Optional[Dict] = None, error: Optional[str] = None):
        """Log box completion with metrics"""
        duration = time.time() - self.box_times.get(box_id, time.time())

        if self.use_rich:
            if success:
                status_icon = "[green]✅[/green]"
                status_text = "[green]Complete[/green]"
            else:
                status_icon = "[red]❌[/red]"
                status_text = "[red]Failed[/red]"

            # Create summary table
            table = Table(show_header=False, box=None, padding=(0, 2))
            table.add_column(style="bold")
            table.add_column()

            table.add_row(status_icon, f"{status_text} ({duration:.2f}s)")

            if metrics:
                for key, value in metrics.items():
                    table.add_row("", f"[cyan]{key}:[/cyan] {value}")

            if error:
                table.add_row("", f"[red]Error:[/red] {error}")

            self.console.print(table)
            self.console.print()  # Add blank line after completion for better separation
        else:
            status = "COMPLETE" if success else "FAILED"
            self.logger.info(f"  {box_id} {status} in {duration:.2f} seconds")

            if metrics:
                for key, value in metrics.items():
                    self.logger.info(f"    {key}: {value}")

            if error:
                self.logger.error(f"    Error: {error}")

    def api_call(self, api_name: str, endpoint: str, status: str = "calling"):
        """Log API calls with details"""
        if self.use_rich:
            icons = {
                "calling": "🔄",
                "success": "✅",
                "error": "❌",
                "timeout": "⏱️"
            }
            icon = icons.get(status, "•")

            colors = {
                "calling": "yellow",
                "success": "green",
                "error": "red",
                "timeout": "orange"
            }
            color = colors.get(status, "white")

            self.console.print(f"    [{color}]{icon} API:[/{color}] {api_name} → {endpoint}")
        else:
            self.logger.info(f"    API: {api_name} -> {endpoint} [{status}]")

    def warning(self, message: str):
        """Log warning message"""
        if self.use_rich:
            self.console.print(f"  [yellow]⚠️  WARNING:[/yellow] {message}")
        else:
            self.logger.warning(f"  WARNING: {message}")

    def error(self, message: str, exception: Optional[Exception] = None):
        """Log error with optional exception"""
        if self.use_rich:
            self.console.print(f"  [red]❌ ERROR:[/red] {message}")
            if exception and self.verbose:
                # Only print exception if we're in an actual exception context
                import sys
                if sys.exc_info()[0] is not None:
                    self.console.print_exception()
                else:
                    self.console.print(f"    [dim]{type(exception).__name__}: {str(exception)}[/dim]")
        else:
            self.logger.error(f"  ERROR: {message}")
            if exception and self.verbose:
                self.logger.exception("Exception details:")

    def pipeline_summary(self, results: Dict):
        """Print final pipeline summary"""
        total_time = time.time() - self.start_time

        if self.use_rich:
            self.console.print()
            self.console.rule("[bold green]PIPELINE COMPLETE[/bold green]", style="green")

            # Create summary table
            summary = Table(title="Pipeline Summary", show_header=True, header_style="bold cyan")
            summary.add_column("Metric", style="cyan", width=30)
            summary.add_column("Value", style="green")

            summary.add_row("Total Time", f"{total_time:.1f} seconds")
            summary.add_row("Success", "✅ Yes" if results.get('success') else "❌ No")
            summary.add_row("Target", results.get('target', 'Unknown'))
            summary.add_row("Candidates Generated", str(results.get('num_candidates', 0)))
            summary.add_row("Generation Method", results.get('generation_method', 'Unknown'))
            summary.add_row("Output Directory", results.get('output_dir', 'None'))

            if results.get('epitope_coverage'):
                summary.add_row("Epitope Coverage", f"{results['epitope_coverage']:.1%}")

            self.console.print(summary)

            # Print any errors
            if not results.get('success') and results.get('error'):
                self.console.print(Panel(
                    f"[red]{results['error']}[/red]",
                    title="Error Details",
                    border_style="red"
                ))
        else:
            self.logger.info("\n" + "="*70)
            self.logger.info("PIPELINE COMPLETE")
            self.logger.info(f"Total Time: {total_time:.1f} seconds")
            self.logger.info(f"Success: {'Yes' if results.get('success') else 'No'}")
            self.logger.info(f"Target: {results.get('target', 'Unknown')}")
            self.logger.info(f"Candidates: {results.get('num_candidates', 0)}")
            self.logger.info(f"Output: {results.get('output_dir', 'None')}")
            self.logger.info("="*70)


class ProgressTracker:
    """Track progress across multiple pipeline stages"""

    def __init__(self, use_rich: bool = True):
        self.use_rich = use_rich and RICH_AVAILABLE
        self.stages = {}
        self.progress = None

        if self.use_rich:
            self.console = Console()

    def add_stage(self, stage_id: str, description: str, total_steps: int):
        """Add a new stage to track"""
        self.stages[stage_id] = {
            'description': description,
            'total': total_steps,
            'current': 0,
            'task_id': None
        }

    def start_tracking(self):
        """Start progress tracking display"""
        if self.use_rich:
            self.progress = Progress(
                SpinnerColumn(),
                TextColumn("[progress.description]{task.description}"),
                BarColumn(),
                TextColumn("[progress.percentage]{task.percentage:>3.0f}%"),
                TimeElapsedColumn(),
                console=self.console
            )
            self.progress.start()

            # Add tasks for each stage
            for stage_id, stage_info in self.stages.items():
                task_id = self.progress.add_task(
                    stage_info['description'],
                    total=stage_info['total']
                )
                self.stages[stage_id]['task_id'] = task_id

    def update_stage(self, stage_id: str, increment: int = 1):
        """Update progress for a stage"""
        if stage_id in self.stages:
            self.stages[stage_id]['current'] += increment

            if self.use_rich and self.progress:
                task_id = self.stages[stage_id]['task_id']
                if task_id is not None:
                    self.progress.update(task_id, advance=increment)

    def complete_stage(self, stage_id: str):
        """Mark a stage as complete"""
        if stage_id in self.stages:
            remaining = self.stages[stage_id]['total'] - self.stages[stage_id]['current']
            if remaining > 0:
                self.update_stage(stage_id, remaining)

    def stop_tracking(self):
        """Stop progress tracking"""
        if self.use_rich and self.progress:
            self.progress.stop()


# Convenience function for quick setup
def setup_pipeline_logger(verbose: bool = True, use_rich: bool = True) -> PipelineLogger:
    """
    Quick setup function for pipeline logger

    Args:
        verbose: Enable verbose logging
        use_rich: Use rich console output if available

    Returns:
        Configured PipelineLogger instance
    """
    return PipelineLogger(verbose=verbose, use_rich=use_rich)


# Example usage
if __name__ == "__main__":
    # Demo the enhanced logger
    logger = setup_pipeline_logger(verbose=True)

    # Start pipeline
    logger.pipeline_start("Design antibodies targeting HER2")

    # Box A
    logger.box_start("BOX_A", "Parse User Input", "Converting natural language to structured request")
    logger.box_progress("Parsing input text", status="info")
    logger.box_progress("Extracting target information", status="success")
    logger.box_metric("Target identified", "HER2")
    logger.box_complete("BOX_A", success=True, metrics={"request_id": "REQ_001"})

    # Box B
    logger.box_start("BOX_B", "LLM Processing", "Using GPT-5-mini for specification parsing")
    logger.api_call("OpenAI", "gpt-5-mini", status="calling")
    time.sleep(0.5)
    logger.api_call("OpenAI", "gpt-5-mini", status="success")
    logger.box_metric("Tokens used", 1250)
    logger.box_complete("BOX_B", success=True)

    # Demonstrate error handling
    logger.box_start("BOX_X", "Test Box", "Demonstrating error handling")
    logger.warning("API rate limit approaching")
    logger.error("Connection timeout", Exception("Timeout after 30s"))
    logger.box_complete("BOX_X", success=False, error="API unavailable")

    # Pipeline summary
    logger.pipeline_summary({
        'success': True,
        'target': 'HER2',
        'num_candidates': 24,
        'generation_method': 'Hybrid (ML + Database)',
        'output_dir': 'working/output/run_20250117',
        'epitope_coverage': 0.85
    })