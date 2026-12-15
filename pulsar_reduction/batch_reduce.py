import glob
import os
import sys

# from multiprocessing import JoinableQueue, Process, Queue

# dictionary of pulsar info
# Epoch/RA is key, value is list with [par file name, DM, period]
psr_info = {
    "B0329": ["B0329+54.par", 26.833, 0.71452],
    "B0355": ["B0355+54.par", 57.142, 0.156384],
    "J1713": ["J1713+0747.par", 15.992196, 0.0045701365],
}

pulsar = sys.argv[1]
basenm = sys.argv[2]
patt = sys.argv[3]


def bash(arg):
    # os.sys(arg)
    try:
        os.system(arg)
    except:  # noqa: E722
        print(f"Can't execute {arg}")


def put_q(q, a):
    q.put(bash)


# y_q = JoinableQueue()
mp_list = []
subdirs = []

dirs = glob.glob(patt)
for mydir in dirs:
    subdir = [x[0] for x in os.walk(mydir)]
    subdirs.append(subdir[1])
    print(subdir[1])

input("Directories OK?")


for i, subdir in enumerate(subdirs):
    print("======================================================================")
    print(f"{i+1}/{len(subdirs)}")
    os.chdir(subdir)
    os.system("rm *fold*fits")
    os.system("rm *cands")

    parfile, dm, per = psr_info[pulsar]

    raw_filenm = glob.glob("*.raw")[0]
    arg = f"python reduce_raw_data.py -o {basenm} --no-zero-dm --no-topocentric --no-search -d {dm} -p {parfile} {raw_filenm}"
    print(arg)
    print(os.getcwd())
    bash(arg)
    os.chdir("../../")

#     this_p = Process(target=bash, args=(arg,))
#     mp_list.append(this_p)
#     this_p.start()


# for mp in mp_list:
#     mp.join()
