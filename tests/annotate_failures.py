"""
Print failed and errored tests from a pytest JUnit XML report as GitHub Actions ::error annotations.

Used by .github/workflows/tests.yml; annotations show on the run summary page and through the
public check-runs API, which (unlike job logs) needs no sign-in.

    python tests/annotate_failures.py test-outputs/junit.xml
"""

import sys
import xml.etree.ElementTree as ET

MAX_ANNOTATIONS = 10   # GitHub shows at most 10 error annotations per step
MAX_CHARS = 3000


def escape(text):
    # workflow-command escaping for the message part of ::error::
    return text.replace('%', '%25').replace('\r', '%0D').replace('\n', '%0A')


def main(path):
    try:
        root = ET.parse(path).getroot()
    except (OSError, ET.ParseError) as exc:
        print(f"::error::No readable test report at {path} ({exc}); the tests probably failed to start.")
        return
    count = 0
    for case in root.iter('testcase'):
        for problem in list(case.findall('failure')) + list(case.findall('error')):
            if count == MAX_ANNOTATIONS:
                print("::error::More failures not shown; see the job log or the uploaded test outputs.")
                return
            name = f"{case.get('classname', '')}.{case.get('name', '')}"
            detail = (problem.get('message') or '') + '\n' + (problem.text or '')
            print(f"::error title={escape(name)}::{escape(detail.strip()[-MAX_CHARS:])}")
            count += 1
    if count == 0:
        print("::error::The Tests step failed but the report lists no failed tests; see the job log.")


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else 'test-outputs/junit.xml')
