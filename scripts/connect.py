"""Connect to a running Fluent session.

Start Fluent yourself (GUI stays visible), writing a server-info file:
    fluent.exe 2ddp -t4 -sifile=fluent_server.txt
then point FLUENT_SIFILE at that file (default: ./fluent_server.txt).
"""
import os
os.environ.setdefault("REMOTING_SERVER_ADDRESS", "127.0.0.1")
import ansys.fluent.core as pf

SIFILE = os.environ.get("FLUENT_SIFILE", "fluent_server.txt")
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def get_solver():
    return pf.connect_to_fluent(server_info_file_name=SIFILE, cleanup_on_exit=False,
                                start_transcript=False)


if __name__ == "__main__":
    s = get_solver()
    print("connected:", s.get_fluent_version())
