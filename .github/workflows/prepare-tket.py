# Copyright Quantinuum
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
# http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

import argparse
import json
import subprocess
import sys

SHARED_OPTIONS = (
    "-o",
    "boost/*:header_only=True",
    "-o",
    "tklog/*:shared=True",
    "-o",
    "tket/*:shared=True",
)


def conan_json(*args: str) -> dict:
    output = subprocess.check_output(["conan", *args, "--format=json"], text=True)
    return json.loads(output)


def run_conan(*args: str) -> None:
    # Keep stdout reserved for the reference passed to later CI steps.
    subprocess.run(["conan", *args], stdout=sys.stderr, check=True)


def binary_missing(install_args: tuple[str, ...]) -> bool:
    graph = conan_json(
        "graph", "info", *install_args, "--package-filter=tket/*", "--filter=binary"
    )
    (tket,) = graph["graph"]["nodes"].values()
    return tket["binary"] == "Missing"


def main() -> None:
    parser = argparse.ArgumentParser(description="Prepare the shared tket package.")
    parser.add_argument("--channel", choices=("ci", "stable"), default="ci")
    args = parser.parse_args()

    recipe_args = ("tket", "--user=tket", f"--channel={args.channel}")
    reference = conan_json("export", *recipe_args)["reference"]
    install_args = ("--requires", reference, *SHARED_OPTIONS)

    if sys.platform == "win32" and binary_missing(install_args):
        # A stable build directory lets ccache reuse Windows build outputs.
        run_conan("build", *recipe_args, *SHARED_OPTIONS, "--build=missing")
        run_conan("export-pkg", *recipe_args, *SHARED_OPTIONS, "-tf", "")
    else:
        run_conan(
            "install", *install_args, "--build=missing", "--envs-generation=false"
        )

    print(reference)


if __name__ == "__main__":
    main()
