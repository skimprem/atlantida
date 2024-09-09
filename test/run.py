import pandas as pd
import datetime as dt
import atlantida
import prolet

config='atlantida.conf'
data='../pyprolet/data/'
output='./'
station='zven'
latitude=55.700
longitude=36.758
altitude=194
day=29
month=6
year=2013
step=1.0
days=2.0

# atlantida.core(
#     config,
#     data,
#     output,
#     station,
#     latitude,
#     longitude,
#     altitude,
#     year,
#     month,
#     day,
#     step,
#     days,
# )

wave="PROLET.GRW"
prolet_ini="filini.ini"
ocean="none"
seamer="none"
messages="none"
unknown="0"
ocnout="Y"
grw="PROLET.GRW"
code=0
common="../pyprolet/data/common/"

filnam = [wave, ocean, seamer, messages]
initim = [year, month, day, unknown]

prolet.routines.prolet(
    prolet_ini,
    filnam,
    station,
    latitude,
    longitude,
    altitude,
    initim,
    days,
    step,
    ocnout,
    code,
    grw,
    common 
)


date_time = pd.DataFrame(
    prolet.inout.date_time,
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
    prolet.inout.prdata,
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

print(df)