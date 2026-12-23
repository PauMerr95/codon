#!/usr/bin/env bash
# Configure codon for Linux/macOS (clang++, Ninja).
set -euo pipefail

for preset in debug release; do
    printf '\n=== Configuring %s ===\n' "$preset"
    cmake --preset "$preset"
done
