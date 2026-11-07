FROM ubuntu:26.04

RUN apt update && apt upgrade -y && apt install -y git clang gcc vim python3 \
    python3-pip libsdl3-0 libsdl3-dev cmake make libeigen3-dev python3-numpy \ 
    python3-matplotlib python3-jupyter-console python3-line-profiler \
    python3-scipy clang-format zsh curl ninja-build

RUN sh -c "$(curl -fsSL https://raw.githubusercontent.com/ohmyzsh/ohmyzsh/master/tools/install.sh)"

RUN git clone https://github.com/emscripten-core/emsdk.git

RUN cd emsdk && ./emsdk install latest && ./emsdk activate latest

RUN echo 'source "/emsdk/emsdk_env.sh"' >> /root/.zshrc