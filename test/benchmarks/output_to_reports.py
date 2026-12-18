import argparse
import json
import os
import platform
import re
import xml.etree.ElementTree as ET
from pathlib import Path


BENCHMARK = "ThermalCavityBenchmark"
SECONDS = r"[0-9]+(?:\.[0-9]+)?"


def cpu_model():
    try:
        with Path("/proc/cpuinfo").open(encoding="utf-8") as cpuinfo:
            for line in cpuinfo:
                key, _, value = line.partition(":")
                if key.strip() == "model name":
                    return value.strip()
    except OSError:
        pass
    return platform.processor() or None


def benchmark_result(log, julia_version):
    total = re.search(rf"^Simulation finished in ({SECONDS}) seconds\.$", log, re.MULTILINE)
    if total is None:
        raise ValueError("missing simulation total in benchmark log")

    execution = re.search(
        r"^Executing on (.+) backend with (\d+) (?:CPU )?threads\.$", log, re.MULTILINE
    )
    if execution is None:
        raise ValueError("missing backend and thread count in benchmark log")

    _, _, stats = log.partition("=== Performance Statistics ===")
    phases = re.findall(rf"^[ \t]+(\w+)[ \t]+({SECONDS}) s$", stats, re.MULTILINE)
    if not phases:
        raise ValueError("missing performance statistics in benchmark log")

    return {
        "schema_version": 1,
        "benchmark": BENCHMARK,
        "commit_sha": os.environ.get("CI_COMMIT_SHA"),
        "commit_timestamp": os.environ.get("CI_COMMIT_TIMESTAMP"),
        "ref": os.environ.get("CI_COMMIT_REF_NAME"),
        "pipeline_id": os.environ.get("CI_PIPELINE_ID"),
        "job_id": os.environ.get("CI_JOB_ID"),
        "job_url": os.environ.get("CI_JOB_URL"),
        "environment": {
            "julia_version": julia_version,
            "backend": execution[1].lower(),
            "threads": int(execution[2]),
            "runner_id": os.environ.get("CI_RUNNER_ID"),
            "cpu_model": cpu_model(),
            "arch": platform.machine(),
        },
        "timings_seconds": {
            "total": float(total[1]),
            "phases": {name: float(seconds) for name, seconds in phases},
        },
    }


def write_junit(result, path):
    timings = result["timings_seconds"]
    total = str(timings["total"])
    phases = timings["phases"]
    suites = ET.Element("testsuites")
    suite = ET.SubElement(
        suites, "testsuite", name=BENCHMARK, tests=str(len(phases) + 1),
        failures="0", errors="0", time=total,
    )
    ET.SubElement(suite, "testcase", name="Total Simulation", classname="Performance", time=total)
    for name, seconds in phases.items():
        ET.SubElement(
            suite, "testcase", name=name.replace("_", " ").title(),
            classname="Performance.Breakdown", time=str(seconds),
        )
    ET.ElementTree(suites).write(path, encoding="utf-8", xml_declaration=True)


def main():
    parser = argparse.ArgumentParser(description="Write benchmark.json and benchmark_report.xml")
    parser.add_argument("log_file", type=Path)
    parser.add_argument("--julia-version", required=True)
    args = parser.parse_args()

    try:
        result = benchmark_result(args.log_file.read_text(encoding="utf-8"), args.julia_version)
    except (OSError, ValueError) as exc:
        parser.exit(1, f"{parser.prog}: {exc}\n")

    Path("benchmark.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    write_junit(result, "benchmark_report.xml")


if __name__ == "__main__":
    main()
