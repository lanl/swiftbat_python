import datetime
import unittest

import swiftbat
import swiftbat.data as swdata


class TriggerQueryTestCase(unittest.TestCase):
    """Offline tests of the ADQL construction"""

    def test_requires_force_for_whole_table(self):
        with self.assertRaises(RuntimeError):
            swdata.triggerrecords()

    def test_trignum_scalar_and_range(self):
        self.assertIn("target_id = 1104735", swdata._triggerquery(trignum=1104735))
        self.assertIn(
            "target_id BETWEEN 1104735 AND 1104873",
            swdata._triggerquery(trignum=[1104873, 1104735]),
        )

    def test_time_window_and_range(self):
        t = datetime.datetime(2022, 5, 1)  # MJD 59700
        q = swdata._triggerquery(time=t, timewindow_d=0.5)
        self.assertIn("time BETWEEN 59699.5 AND 59700.5", q)
        q = swdata._triggerquery(
            time=["2022-05-01", datetime.datetime(2022, 5, 2, tzinfo=datetime.UTC)]
        )
        self.assertIn("time BETWEEN 59700.0 AND 59701.0", q)

    def test_where_and_order(self):
        q = swdata._triggerquery(trignum=1, where="bat_peak_rate > 1000")
        self.assertTrue(q.startswith("SELECT * FROM swifttdrss WHERE "))
        self.assertIn("(bat_peak_rate > 1000)", q)
        self.assertTrue(q.endswith("ORDER BY time"))


class HeasarcTestCase(unittest.TestCase):
    """Tests that need HEASARC; skipped if it can't be reached"""

    def test_trigger_records_and_tte(self):
        try:
            records = swdata.triggerrecords(trignum=[1104735, 1104873])
        except Exception as e:
            self.skipTest(f"HEASARC not reachable: {e}")
        self.assertGreater(len(records), 0)
        r = records[0]
        t = swiftbat.mjd2datetime(r["time"])
        urls = swdata.tte_urls(r["target_id"], t)
        self.assertTrue(all(u.endswith(".evt.gz") for u in urls))


if __name__ == "__main__":
    unittest.main()
