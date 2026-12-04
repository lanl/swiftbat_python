import unittest
from pathlib import Path

import swiftbat
from swiftbat.clockinfo import clockErrData


class ClockTestCase(unittest.TestCase):
    def test_utcf(self):
        testvector = [
            (swiftbat.string2met("2018-08-29 23:31:01", correct=False), -21.50867)
        ]
        clockerrdata = clockErrData()
        clockerrfile = Path(clockerrdata._clockfile)
        self.assertTrue(clockerrfile.exists())
        for t, utcf_expected in testvector:
            utcf_returned = swiftbat.utcf(t)
            self.assertAlmostEqual(utcf_returned, utcf_expected, places=3)

    def test_clockfile_is_bundled(self):
        """The clock file comes from the package, never from the network or ~/.swift"""
        clockfile = Path(clockErrData().clockfile())
        self.assertEqual(
            clockfile.parent, Path(swiftbat.clockinfo.__file__).parent / "localdata"
        )


if __name__ == "__main__":
    unittest.main()
