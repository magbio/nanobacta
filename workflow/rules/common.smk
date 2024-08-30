"""
Copyright (c) 2023, Mostafa Abdel-Glil (mostafa.abdelglil@fli.de)

Redistribution and use in source and binary forms, with or without modification, are permitted provided that the following conditions are met:

1. Redistributions of source code must retain the above copyright notice, this list of conditions and the following disclaimer.

2. Redistributions in binary form must reproduce the above copyright notice, this list of conditions and the following disclaimer in the documentation and/or other materials provided with the distribution.

3. Neither the name of the copyright holder nor the names of its contributors may be used to endorse or promote products derived from this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
"""

NOFORMAT = "\033[0m"
BOLD = "\033[1m"
UNDERLINE = "\033[4m"
RED = "\033[31m"
GREEN = "\033[32m"
YELLOW = "\033[93m"

# DIRS: 2_results_per_sample #NO starting slash


# DIRS: 3_results_all_samples




onstart:
    print(r"""

      _   _                       _                   _         
     | \ | |                     | |                 | |        
     |  \| |  __ _  _ __    ___  | |__    __ _   ___ | |_  __ _ 
     | .   | / _  || '_ \  / _ \ | '_ \  / _  | / __|| __|/ _  |
     | |\  || (_| || | | || (_) || |_) || (_| || (__ | |_| (_| |
     |_| \_| \__,_||_| |_| \___/ |_.__/  \__,_| \___| \__|\__,_|
                                                                
     Assemble Oxford Nanopore sequencing data of bacterial genomes

    """)
    sys.stdout.flush()  # output is flushed immediately



onsuccess:
    print(
        YELLOW
        + BOLD
        + "\n\n                  "
        + program_name
        + NOFORMAT
        + GREEN
        + r"""
         ______ _       _     _              _
        |  ____(_)     (_)   | |            | |
        | |__   _ _ __  _ ___| |__   ___  __| |
        |  __| | | '_ \| / __| '_ \ / _ \/ _` |
        | |    | | | | | \__ | | | |  __| (_| |
        |_|    |_|_| |_|_|___|_| |_|\___|\__,_|   !!Congrats!!


    """
        + NOFORMAT
    )
    sys.stdout.flush()  # output is flushed immediately



