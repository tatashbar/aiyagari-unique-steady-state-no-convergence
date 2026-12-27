"""Compile a C++ kernel into a shared library and load it.

Linux: overflow checks report the error and stop the program.
Windows (MinGW g++, which has no sanitizer runtime): the same checks
stop the program with an illegal instruction. In both cases a signed
overflow can never pass unnoticed. Needs g++ with C++17.
"""
import ctypes as ct, os, shutil, subprocess, tempfile, threading

def large_stack(f):
    """Run f in a thread with a 128 MB stack (the Windows default is 1 MB)."""
    def call(*args):
        out = []
        old = threading.stack_size(1 << 27)
        t = threading.Thread(target=lambda: out.append(f(*args)))
        t.start(); t.join(); threading.stack_size(old)
        return out[0]          # fails if the kernel stopped
    return call

def load(source, checks='signed-integer-overflow'):
    folder = tempfile.mkdtemp(prefix='kernel_')
    lib = os.path.join(folder, 'check.dll' if os.name == 'nt' else 'check.so')
    stop = ['-fsanitize-trap=all', '-static'] if os.name == 'nt' else ['-fPIC', '-fno-sanitize-recover=all']
    subprocess.run(['g++', '-std=c++17', '-O3', '-shared', '-fsanitize=' + checks,
                    *stop, str(source), '-o', lib], check=True)
    test = ct.CDLL(lib).verify
    test.argtypes = [ct.c_int, ct.c_int, ct.POINTER(ct.c_longlong)]
    if os.name == 'nt':  # Windows keeps a loaded library locked
        return large_stack(test)
    shutil.rmtree(folder)
    return test
