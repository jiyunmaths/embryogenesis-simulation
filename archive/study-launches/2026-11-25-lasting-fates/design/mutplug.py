import importlib.machinery as m, os, sys
T, F = os.environ.get('MUT_TARGET', ''), os.environ.get('MUT_FILE', '')
if T:
    o = m.SourceFileLoader.get_data
    def g(self, path):
        if os.path.basename(str(path)) == T: return open(F, 'rb').read()
        return o(self, path)
    m.SourceFileLoader.get_data = g
