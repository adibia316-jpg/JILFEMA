"""Short Windows runtime paths, retry behaviour and launch argument handling (stdlib only)."""
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import shutil
import unittest
from unittest.mock import patch
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import windows_setup as W


class WindowsLauncherTests(unittest.TestCase):
    def test_runtime_identity_and_override(self):
        with tempfile.TemporaryDirectory() as directory:
            env={'LOCALAPPDATA':directory}
            one=W.runtime_dir(b'pandas>=2\n',env)
            self.assertEqual(one,W.runtime_dir(b'pandas>=2\r\n',env))
            self.assertNotEqual(one,W.runtime_dir(b'pandas>=3\n',env))
            self.assertEqual(one.parent,Path(directory)/'JILFEMA'/'v')
            self.assertEqual(len(one.name),12)
            custom=Path(directory)/'custom runtime'
            self.assertEqual(W.runtime_dir(b'x',{'JILFEMA_VENV':str(custom)}),custom)
            with self.assertRaises(ValueError):W.runtime_dir(b'x',{'JILFEMA_VENV':'relative'})

    def test_failure_retries_and_success_skips_install(self):
        with tempfile.TemporaryDirectory() as directory:
            app=Path(directory)/'App with spaces';app.mkdir()
            (app/'requirements.txt').write_text('example-package==1\n')
            env={'LOCALAPPDATA':str(Path(directory)/'local')}
            folder=W.runtime_dir((app/'requirements.txt').read_bytes(),env)
            def create(path):
                py=W.env_python(Path(path));py.parent.mkdir(parents=True);py.touch()
            calls=[]
            def failed(args,**kw):
                calls.append(args)
                if '-r' in args:raise subprocess.CalledProcessError(1,args)
                return subprocess.CompletedProcess(args,0)
            with patch.object(W.venv,'EnvBuilder') as builder,patch.object(W.subprocess,'run',side_effect=failed):
                builder.return_value.create.side_effect=create
                with self.assertRaises(subprocess.CalledProcessError):W.ensure_runtime(app,env)
            self.assertFalse((folder/'requirements.installed').exists())
            with patch.object(W.subprocess,'run',return_value=subprocess.CompletedProcess([],0)) as runner:
                py=W.ensure_runtime(app,env)
                self.assertTrue((folder/'requirements.installed').exists())
                requirements_call=next(c.args[0] for c in runner.call_args_list if '-r' in c.args[0])
                self.assertEqual(requirements_call[-1],str(app/'requirements.txt'))
                self.assertIn('--require-virtualenv',requirements_call)
            with patch.object(W.subprocess,'run') as runner:
                self.assertEqual(W.ensure_runtime(app,env),py)
                runner.assert_not_called()
            self.assertFalse((app/'.venv').exists())

    def test_launch_uses_environment_python_and_app_working_directory(self):
        with tempfile.TemporaryDirectory() as directory:
            app=Path(directory)/'App with spaces';app.mkdir()
            python=Path(directory)/'runtime'/'python.exe'
            with patch.object(W,'ensure_runtime',return_value=python),patch.object(W.subprocess,'call',return_value=0) as launch:
                self.assertEqual(W.main(app),0)
                launch.assert_called_once_with([str(python),str(app.resolve()/'launch.py'),'--browser'],cwd=app.resolve())

    def test_optional_workbench_uses_same_runtime_without_streamlit_launcher(self):
        with tempfile.TemporaryDirectory() as directory:
            app = Path(directory) / 'App with spaces'
            app.mkdir()
            python = Path(directory) / 'runtime' / 'python.exe'
            with (patch.object(W, 'ensure_runtime', return_value=python),
                  patch.object(W.subprocess, 'call', return_value=0) as launch,
                  patch.object(sys, 'argv', ['windows_setup.py', '--workbench'])):
                self.assertEqual(W.main(app), 0)
                launch.assert_called_once_with([str(python), str(app.resolve() / 'workbench.py')], cwd=app.resolve())

    @unittest.skipUnless(os.name == 'nt', 'native cmd.exe check')
    def test_batch_runs_from_folder_with_spaces(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory)
            app=root/'App with spaces';app.mkdir()
            stub=root/'stub';stub.mkdir()
            (stub/'python.cmd').write_text('@echo off\necho %* > "%JILFEMA_LAUNCH_LOG%"\necho %CD% >> "%JILFEMA_LAUNCH_LOG%"\nexit /b 0\n')
            batch=app/'start_windows.bat'
            shutil.copy(Path(__file__).resolve().parents[1]/'start_windows.bat',batch)
            logfile=root/'called.txt'
            env=dict(os.environ,PATH=str(stub)+os.pathsep+os.environ['PATH'],JILFEMA_LAUNCH_LOG=str(logfile))
            result=subprocess.run(f'cmd /d /c ""{batch}""',input='',capture_output=True,text=True,env=env)
            self.assertTrue(logfile.exists(),result.stdout+result.stderr)
            lines=logfile.read_text().splitlines()
            self.assertEqual(lines[0].strip(),'windows_setup.py')
            self.assertEqual(Path(lines[1].strip()),app)

    def test_real_virtual_environment_at_short_external_path(self):
        # No network or scientific packages: verify a real environment interpreter starts.
        with tempfile.TemporaryDirectory() as directory:
            folder=Path(directory)/'runtime'
            W.venv.EnvBuilder(with_pip=False).create(folder)
            result=subprocess.run([str(W.env_python(folder)),'-c',
                                   'import sys; print(sys.prefix != sys.base_prefix)'],capture_output=True,text=True,check=True)
            self.assertEqual(result.stdout.strip(),'True')


if __name__=='__main__':unittest.main()
