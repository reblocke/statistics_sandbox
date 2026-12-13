"""Recheck clinical phrases in short, unprompted excerpts of the delivered AAC."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess

import numpy as np
from pywhispercpp.model import Model


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def read(path):
    return json.loads(path.read_text())


parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("delivery",type=Path)
parser.add_argument("model",type=Path)
parser.add_argument("output",type=Path)
args=parser.parse_args()
movie=args.delivery/"covariate-adjustment.captioned.mp4"
starts={row["chapter"]:row["start"] for row in read(args.delivery/"chapters.json")}
model=Model(str(args.model), n_threads=2, language="en", print_progress=False, print_realtime=False,
            print_timestamps=False, redirect_whispercpp_logs_to=None, context_params={"use_gpu":False})
pcm=subprocess.check_output(["ffmpeg","-v","error","-i",str(movie),"-map","0:a:0","-ac","1","-ar","16000","-f","f32le","-"])
track=np.frombuffer(pcm,dtype="<f4")
checks=[("01","balanced"),("01","spread"),("02","cancel"),("03","raw"),("03","se"),("04","variance"),("04","precision"),("04","correct"),("05","question"),("05","narrow"),("05","read")]
rows=[]
for chapter,beat in checks:
    receipt=read(args.delivery/".verification-inputs"/"timing"/f"{chapter}.json")
    part=next(r for r in receipt["beats"] if r["id"]==beat)
    cues=part["cues"]
    first=starts[chapter]+cues[0]["speech_start"]-.10
    last=starts[chapter]+cues[-1]["speech_end"]+.12
    excerpt=track[round(16000*first):round(16000*last)]
    padded=np.pad(excerpt,(8000,8000))
    recognized=" ".join(s.text.strip() for s in model.transcribe(padded, no_context=True, temperature=0.0))
    rows.append({"chapter":chapter,"beat":beat,"start":round(first,3),"end":round(last,3),
                 "authored":" ".join(c["text"] for c in cues),"recognized":recognized})
    print(chapter,beat,recognized,flush=True)
fingerprint=subprocess.check_output(["ffmpeg","-v","error","-i",str(movie),"-map","0:a:0","-c:a","copy","-f","hash","-"]).decode().strip()
args.output.write_text(json.dumps({"method":"Unprompted local ASR on single beats trimmed from the continuous AAC decode, with 0.5 s silence padding at each end.",
                                  "movie_sha256":sha(movie),"audio_fingerprint":fingerprint,"model":args.model.name,"model_sha256":sha(args.model),"phrases":rows},indent=2)+"\n")
