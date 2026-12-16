from os import path
import numpy as np
import pandas as pd
import datetime as dt
import mprolet as mprolet
from pkg_resources import resource_filename

class Prolet(object):

    """_summary_

    Args:
        object (_type_): _description_
    """

    def proc(
        self,
        filini,
        filnam,
        station_name,
        latitude,
        longitude,
        height,
        initim,
        dlit,
        step,
        ocnout,
        kod,
        grw):

        """_summary_

        Args:
            ini (_type_): _description_
            grw (_type_): _description_
            data (_type_): _description_

        Returns:
            _type_: _description_
        """        

        data = resource_filename('pyprolet', 'data/common/')

        mprolet.routines.prolet(
            filini,
            filnam,
            station_name,
            latitude,
            longitude,
            height,
            initim,
            dlit,
            step,
            ocnout,
            kod,
            grw,
            data
        )

        return True

    def result(self):

        """_summary_

        Returns:
            _type_: _description_
        """        

        date_time = pd.DataFrame(
            mprolet.inout.date_time,
            columns=[
                'year',
                'month',
                'day',
                'hour',
                'minute',
                'second',
            ]
        )

        data = pd.DataFrame(
            mprolet.inout.prdata,
            columns=[
                'tide',
                'tide+body',
                'ocean',
            ]
        )

        df = pd.concat(
            [
                date_time.apply(lambda x: dt.datetime(
                    x['year'],
                    x['month'],
                    x['day'],
                    x['hour'],
                    x['minute'],
                    x['second'],
                    ), axis=1),
                data
            ], axis=1
        )
        df.columns = ['date_time', 'tide', 'tide+body', 'ocean']

        return df