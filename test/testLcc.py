
# -*- coding: utf-8 -*-

# Test L{lcc} module.

__all__ = ('Tests',)
__version__ = '26.07.24'

from bases import startswith, TestsBase

from pygeodesy import F_D, F_DMS, Conic, Conics, Datums, Lcc, toLcc


class Tests(TestsBase):

    def testBeLb(self):

        c = Conics.Be08Lb
        r = c.reverse4(655766.5, 633884.6)
        self.test(c.name, r, "(50.515697, 4.45, 0, Datum(name='GRS80', ", known=startswith, nl=1)
        f = c.forward3(r)
        self.test(c.name, f, '(655766.5, 633884.599999, 0)')

        c = Conics.Be72Lb
        r = c.reverse4(155763.88, 132693.38)
        self.test(c.name, r, "(50.505555, 4.448737, 0, Datum(name='ED50', ", known=startswith, nl=1)
        f = c.forward3(r)
        self.test(c.name, f, '(155763.88, 132693.379999, 0)')

        c = Conics.Be72NLb
        r = c.reverse4(155762.6, 133883.2)
        self.test(c.name, r, "(50.516251, 4.448737, 0, Datum(name='ED50', ", known=startswith, nl=1)
        f = c.forward3(r)
        self.test(c.name, f, '(155762.6, 133883.199999, 0)')

        c = Conics.Be72RLb
        r = c.reverse4(156512.08, 132694.21)
        self.test(c.name, r, "(50.505555, 4.448737, 0, Datum(name='ED50', ", known=startswith, nl=1)
        f = c.forward3(r)
        self.test(c.name, f, '(156512.08, 132694.209999, 0)')

        c = Conics.Be50Lb
        r = c.reverse4(155818.9, 132543.24)
        self.test(c.name, r, "(50.505, 4.449512, 0, Datum(name='ED50', ", known=startswith, nl=1)
        f = c.forward3(r)
        self.test(c.name, f, '(155818.9, 132543.239999, 0)')

    def testConic(self, module, n=''):

        self.subtitle(module, 'Conic')

        LatLon = module.LatLon

        n = 'Snyder' + str(n)
        # Snyder, pp 297 <https://Pubs.USGS.gov/pp/1395/report.pdf>
        c = Conic(LatLon(23, -96, datum=Datums.NAD27), 33, 45, E0=0, N0=0, name=n)
        self.test(n, c, "name='%s', lat0=23, lon0=-96, par1=33, par2=45, E0=0, N0=0, k0=1, SP=2, datum=Datum(name='NAD27', ellipsoid=Ellipsoids.Clarke1866, transform=Transforms.NAD27)" % (n,))

        n = '_' + n
        c = Conic(LatLon(23, -96, datum=Datums.NAD27), 33, name=n)
        self.test(n, c, "name='%s', lat0=23, lon0=-96, par1=33, E0=0, N0=0, k0=1, SP=1, datum=Datum(name='NAD27', ellipsoid=Ellipsoids.Clarke1866, transform=Transforms.NAD27)" % (n,))
        c = c.toDatum(Datums.NAD83)
        self.test(n, c, "name='%s', lat0=23, lon0=-96, par1=33, E0=0, N0=0, k0=1, SP=1, datum=Datum(name='NAD83', ellipsoid=Ellipsoids.GRS80, transform=Transforms.NAD83)" % (n,))

        self.test(n + ' .auth', repr(c.auth), "''")
        self.test(n + ' .opt3', c.opt3, '0.0')
        self.test(n + ' .latlon0', c.latlon0, '(23.0, -96.0)')
        self.test(n + ' .philam0', c.philam0, '(0.401426, -1.675516)')

    def testLcc(self, module):

        self.subtitle(module, 'Lcc')

        LatLon = module.LatLon

        lb = Lcc(448251, 5411932.0001, name='lb1')
        self.test('lb1', lb.toStr(4), '448251.0 5411932.0001')
        self.test('lb1', lb.toStr(sep=', '), '448251, 5411932')
        self.test('lb1', lb.toRepr(), '[E:448251, N:5411932]')
        self.test('lb1', lb.conic.name2, 'WRF_Lb.WGS84')
        self.test('lb1', lb.name, 'lb1')
        self.test('lb1', lb.latlon, '(81.929348, -79.558697)')
        self.test('lb1', lb.philam, '(1.429937, -1.388561)')

        ll = LatLon(46.5, 3)
        self.test('LatLon', ll, '46.5°N, 003.0°E')
        self.test('LatLon', ll.toStr(form=F_DMS), '46°30′00.0″N, 003°00′00.0″E')
        lb = toLcc(ll, conic=Conics.Fr93Lb)
        self.test('toLcc1', str(lb), '700000 6600000')
        self.test('toLcc1', lb.toLatLon(LatLon), '46.5°N, 003.0°E')

        lb = Lcc(1894410.9, 1564649.5, conic=Conics.Snyder, name='lb2')
        self.test('lb2', lb, '1894411 1564650')
        self.test('lb2', lb.conic.datum.ellipsoid.name, 'Clarke1866')
        self.test('lb2', lb.name, 'lb2')
        ll = lb.toLatLon(LatLon)  # Clark1866
        self.test('toLatLon2', ll.toStr(prec=6, form=F_D), '35.0°N, 075.0°W')
        self.test('toLatLon2', ll.toStr(prec=4, form=F_DMS), '35°00′00.0007″N, 074°59′59.9997″W')
        self.test('toLatLon2', ll.datum.name, 'NAD27')
        lb = toLcc(ll, conic=Conics.Snyder)
        self.test('toLcc2', lb.toStr(prec=1), '1894410.9 1564649.5')
        self.test('toLcc2', lb.toRepr(), '[E:1894411, N:1564649]')
        self.test('toLcc2', lb.conic.name2, 'Snyder.NAD27', nt=1)

        # 1-SP conics with k0 < 1, values from PROJ, EPSG:26191 and EPSG:26192
        for c, lat, lon, x in ((Conics.MaNLb, 34.0, -6.8, '370699.465 378478.184'),
                               (Conics.MaSLb, 30.4, -9.6, '96593.743 384891.897')):
            lb = toLcc(LatLon(lat, lon, datum=c.datum), conic=c)
            self.test(c.name, lb.toStr(prec=3), x)
            ll = lb.toLatLon(LatLon)
            self.test(c.name, ll.toStr(prec=6, form=F_D), LatLon(lat, lon).toStr(prec=6, form=F_D), nt=1)

        for n, c in Conics.items(all=True, asorted=True):  # PYLINT E1120
            d = abs(c.par1 - c.par2)
            if d > 0:  # test corners of the conic
                for ll in (LatLon(c.par1, c.lon0 - d, datum=c.datum),
                           LatLon(c.par1, c.lon0,     datum=c.datum),
                           LatLon(c.par1, c.lon0 + d, datum=c.datum),
                           LatLon(c.par2, c.lon0 - d, datum=c.datum),
                           LatLon(c.par2, c.lon0,     datum=c.datum),
                           LatLon(c.par2, c.lon0 + d, datum=c.datum)):
#                   self.test(n, ll, str(ll))  # PYCHOK expected
                    lb = toLcc(ll, conic=c)
#                   self.test(n, lb, '')
                    ll_ = lb.toLatLon(LatLon)
                    self.test(n, ll, str(ll_))
                    self.test(n, ll.datum.name, ll_.datum.name, nt=1)


if __name__ == '__main__':

    from pygeodesy import ellipsoidalNvector, ellipsoidalVincenty, lcc

    # Snyder, pp 297 <https://Pubs.USGS.gov/pp/1395/report.pdf>
    Conic(ellipsoidalVincenty.LatLon(23, -96, datum=Datums.NAD27),
                                     33, 45, E0=0, N0=0, name='Snyder')

    t = Tests(__file__, __version__, lcc)

    t.testLcc(ellipsoidalNvector)
    t.testLcc(ellipsoidalVincenty)

    t.testConic(ellipsoidalNvector, 'N')
    t.testConic(ellipsoidalVincenty, 'V')

    for n in ('', 'N', 'V'):
        Conics.unregister('Snyder' + n)  # PYLINT E1120

    t.testBeLb()

    t.results()
    t.exit()
