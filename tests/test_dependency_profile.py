"""Package-profile selection and cache invalidation; no network install needed."""
from pathlib import Path
import sys
import tempfile
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from dependency_setup import installation_plan


def test_profile_selection_and_constraint_updates():
    with tempfile.TemporaryDirectory() as folder:
        root=Path(folder)
        (root/'requirements.txt').write_text('numpy>=1\n')
        (root/'requirements-tested-py312.txt').write_text('-r requirements.txt\n-c constraints-py312.txt\n')
        constraint=root/'constraints-py312.txt';constraint.write_text('numpy==2\n')
        selected,before=installation_plan(root,(3,12),'auto')
        assert selected.name=='requirements-tested-py312.txt'
        constraint.write_text('numpy==3\n')
        assert installation_plan(root,(3,12),'auto')[1]!=before
        assert installation_plan(root,(3,11),'auto')[0].name=='requirements.txt'
        assert installation_plan(root,(3,12),'compatible')[0].name=='requirements.txt'
        try:installation_plan(root,(3,11),'tested')
        except ValueError as exc:assert '3.12' in str(exc)
        else:raise AssertionError('Unsupported tested interpreter accepted')


if __name__=='__main__':
    test_profile_selection_and_constraint_updates();print('passed: package profile and constraint invalidation')
