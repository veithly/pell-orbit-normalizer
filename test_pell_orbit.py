from decimal import Decimal, localcontext
from math import isqrt
from random import Random
import unittest
from pell_orbit import balance, _power, _mul


def slow_reference(d, a, b, u, v):
    with localcontext() as ctx:
        ctx.prec = 80
        root = Decimal(d).sqrt()
        unit = u + v * root
        norm = a * a - d * b * b
        tol = Decimal("1e-60")
        k = 0
        while True:
            ratio = (a + b * root)**2 / norm
            if ratio >= unit - tol:
                a, b = a*u - d*b*v, b*u - a*v
                k -= 1
            elif ratio < 1/unit - tol:
                a, b = a*u + d*b*v, b*u + a*v
                k += 1
            else:
                return (a, b, k)


class OrbitTests(unittest.TestCase):
    def test_against_slow_reference(self):
        rng = Random(220517)
        fields = [(2,3,2),(3,2,1),(5,9,4),(6,5,2),(7,8,3),(10,19,6),(13,649,180)]
        for d,u,v in fields:
            for _ in range(180):
                b = rng.randrange(-1500, 1501)
                a = isqrt(d*b*b) + rng.randrange(1,45)
                ap,bp,k = balance(d,a,b,u,v)
                self.assertEqual((ap,bp,k), slow_reference(d,a,b,u,v))
                self.assertEqual(a*a-d*b*b, ap*ap-d*bp*bp)
                self.assertEqual(balance(d,ap,bp,u,v), (ap,bp,0))

    def test_half_open_boundary(self):
        self.assertEqual(balance(2,4,2,3,2), (4,-2,-1))
        self.assertEqual(balance(2,4,-2,3,2), (4,-2,0))

    def test_large_unit_exponents(self):
        for sign in (1,-1):
            unit_power = _power(2,(3,sign*2),4096)
            a,b = _mul(2,(5,1),unit_power)
            self.assertGreater(a.bit_length(), 10000)
            self.assertEqual(balance(2,a,b,3,2), (5,1,-sign*4096))

    def test_invalid(self):
        for args in [(4,4,1,3,2),(2,1,3,3,2),(2,-3,0,3,2),(2,4,2,2,1)]:
            with self.assertRaises(ValueError):
                balance(*args)
        with self.assertRaises(TypeError):
            balance(2,4.0,2,3,2)


if __name__ == "__main__":
    unittest.main()
