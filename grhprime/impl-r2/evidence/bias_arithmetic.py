"""Check the rational upper and lower estimates in the independent review note."""
from fractions import Fraction as F

T = 1 << 64
a = F(69, 100)
b = 22
qlog = 91800
coefficient = 60000
assert (F(qlog, 2) + 33) / F(79, 100) < coefficient
additive = 2*coefficient + 45*coefficient + F(45*qlog, 2) + 1200 + F(131072*45**2, 2)
assert additive < 140_000_000
constant_integral = 2/a + 5/a**2
low_integral = 2*(1 << 16)*((2/a + 4/a**2)/(1 << 32) + 2/a**3)
high_integral = (1 << 32)*(F(2, 3)*(F(2, b)+F(4, b*b)) + F(4, b**3))
positive_sum = 120_000*(low_integral + high_integral) + 140_000_000*constant_integral
corrections = (1 << 32) + 62*(1 << 22) + 2
numerator = positive_sum + corrections
denominator = F(T, 135)-131075
bias = numerator / denominator
assert bias < F(254, 1_000_000)
print(f'weighted numerator upper bound < {numerator.__ceil__()}')
print(f'weighted denominator lower bound > {denominator.__floor__()}')
print(f'exact upper ratio = {bias.numerator}/{bias.denominator}')
print('ratio < 0.000254')
