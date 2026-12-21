"""gui - Visor interactivo, grabador, analizador y explicador para Entosys-SIM v3."""
from .recorder import Recorder, describe_rule, rule_io
from .viewer import build_html

__all__ = ["Recorder", "describe_rule", "rule_io", "build_html"]
