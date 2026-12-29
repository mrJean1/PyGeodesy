
# -*- coding: utf-8 -*-

# Test L{datums} and transforms.

__all__ = ('Tests',)
__version__ = '26.12.26'

from bases import TestsBase

from pygeodesy import Datum, Datums, Ellipsoid, Ellipsoids, map2, \
                      R_M, Similarity, Transform, Transforms
from pygeodesy.datums import _spherical_datum

from math import degrees


class Tests(TestsBase):

    def testDatum(self):
        # datum module tests
        E = Ellipsoid(1000, 1000, 0, name='TestEllipsiod')
        self.test('ellipsoid', E is Ellipsoids.TestEllipsiod, True)
#       print(Ellipsoid())

        T = Transform(name='TestTransform')
        self.test('transform', T is Transforms.TestTransform, True)
#       print(Transform())

        D = Datum(E, T, name='TestDatum')
        self.test('datum', D is Datums.TestDatum, True)
#       print(Datum())

        e = Ellipsoids.unregister('TestEllipsiod')  # PYLINT E1120
        self.test(e.name, e, E)
        t = Transforms.unregister('TestTransform')  # PYLINT E1120
        self.test(t.name, t, T)
        d = Datums.unregister('TestDatum')  # PYLINT E1120
        self.test(d.name, d, D)

        T = Transforms.ED50
        t = T.inverse().inverse(name="ED50_")
        self.test('ED50.inverse().inverse()', t == T, True)

        S = Datums.Sphere
        self.test(S.name, _spherical_datum(R_M) is S, True)

    def testDatums(self):
        self.test(all.__name__, Datums.register(all), all.__name__, nl=1)  # PYLINT E1120
        n = 0
        for _, d in Datums.items(asorted=True):  # PYLINT E1120
            self.test(d.name, d, d, nl=1)
            e = d.ellipsoid
            self.test(e.name, e, e)
            t = d.transform
            self.test(t.name, t, t)
            n += 1
        self.test('total', n, 19, nl=1)

    def testEPSG(self):  # courtesy Nezhinsky <https://GitHub.com/mrJean1/PyGeodesy/pull/89>
        # WGS84 to datum, expected from the EPSG transformation, reversed
        for T, e, m, w, x in ((Transforms.BD72,           15929, 0.02, (4023361.7,  306049.2, 4923026.2), (4023487.34,  305969.39, 4923126.79)),
                              (Transforms.DHDN,            1777, 2.0,  (4052169.7,  620069.1, 4869931.3), (4051536.01,  620044.24, 4869480.75)),
                              (Transforms.Krassovski1940,  1675, 0.02, (3785041.5,  901724.1, 5036864.6), (3785018.87,  901848.98, 5036948.38)),
                              (Transforms.Krassowsky1940,  1675, 0.02, (3785041.5,  901724.1, 5036864.6), (3785018.87,  901848.98, 5036948.38)),
                              (Transforms.MGI,             1618, 0.02, (4085710.7, 1200165.8, 4732469.0), (4085120.48, 1200085.7,  4731992.92)),
                              (Transforms.NTF,             1193, 0.02, (4201502.0,  172421.0, 4779518.0), (4201670.0,   172481.0,  4779198.0)),
                              (Transforms.WGS72,           1238, 0.02, (3978642.5,   -6944.0, 4968362.5), (3978641.61,  -6954.68, 4968356.91))):
            t = T.transform(*w)
            d = max(abs(a - b) for a, b in zip(t, x))
            self.test('EPSG:%s %s' % (e, T.name), d < m, True)

    def testSimilarity(self):
        for T, x in ((Similarity(tx=565.7381, ty=50.4018,  tz=465.2904, s=4.07244,
                                 rx=1.91514,  ry=-1.60363, rz=9.09546, name='_xRD2ETRS'),
                     '(3945490.847071, 325245.322152, 4984379.549295)'),
                     (Similarity(tx=-565.7346, ty=-50.4058, tz=-465.2895, s=-4.07242,
                                 rx=-1.91513,  ry=1.60365,  rz=-9.09546, name='_xETRS2RD'),
                     '(3944359.917728, 325145.721259, 4983449.176491)')):
            t = T.toStr(prec=8)
            self.test(T.name, t, t, nl=1)
            for r, s, t in zip((T.rx, T.ry, T.rz), (T.sx, T.sy, T.sz), 'xyz'):
                self.test(T.name + '.' + t, degrees(r), s / 3600, fmt='%.5e')
#           A = 3904046.1730176862, 368161.3118488123, 5013449.0509925615  # Amersfoort RD
            A = 3904046.17302,      368161.31185,      5013449.05099  # Amersfoort RD
            r = T.transform(3944925.380652793, 325195.5237056559, 4983914.362442657, A)
            self.test(T.name, r, x)
            r = T.transform(r.x, r.y, r.z, A, inverse=True)
            self.test(T.name, r, '(3944925.381, 325195.524, 4983914.362)', known=map2(int, r)==
                                  (3944925,     325195,     4983914))


if __name__ == '__main__':

    from pygeodesy import datums  # private

    t = Tests(__file__, __version__, datums)
    t.testDatum()
    t.testDatums()
    t.testEPSG()
    t.testSimilarity()
    t.results()
    t.exit()
