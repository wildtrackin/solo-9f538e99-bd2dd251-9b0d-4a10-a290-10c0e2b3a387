FROM node:22-alpine
WORKDIR /app
COPY package.json ./
COPY solver ./solver
COPY web ./web
EXPOSE 8080
USER node
# Static-only server: cap V8 heaps so the process stays well inside the 64MiB limit.
CMD ["node", "--max-old-space-size=32", "--max-semi-space-size=1", "web/server.js"]
