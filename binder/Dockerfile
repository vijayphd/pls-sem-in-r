FROM rocker/binder:4.4.2

# Copy the repo into ${HOME} and make the notebook user own it
USER root
COPY . ${HOME}
RUN chown -R ${NB_USER} ${HOME}
USER ${NB_USER}

RUN R --quiet -f binder/install.R
