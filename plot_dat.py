import pandas as pd
import matplotlib
import matplotlib.pyplot as plt
import sys



data_filename = sys.argv[1]  # assign.27773.txt
assign_filename = sys.argv[2]  # assign.27773.txt


# matplotlib.use('Agg')
matplotlib.use('TkAgg')


df = pd.read_csv(data_filename, header=None, sep=' ')
df.columns=['x', 'y']
print(df)

x = df['x'].values
y = df['y'].values
plt.scatter(x,y)
plt.show()


# sys.exit(1)

# df2 = pd.read_csv('assign.27589.txt', header=None, sep=' ', index_col=0)
df2 = pd.read_csv(assign_filename, header=None, sep=' ', index_col=0)
# df2.columns=['id', 'cno']
df2 = df2.sort_index(ascending=True)
df2.columns=['cid']
print(df2)

df['cid'] = df2['cid']

print(df)


x = df['x'].values
y = df['y'].values
cid = df['cid'].values
plt.scatter(x,y,c=cid)
plt.show()



