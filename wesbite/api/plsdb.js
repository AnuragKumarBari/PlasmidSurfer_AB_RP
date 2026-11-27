const PLSDB_API =
  "https://ccb-microbe.cs.uni-saarland.de/plsdb2025/api/sequence/";

const MAX_UPLOAD_BYTES = 25 * 1024 * 1024; // 25 MB safety limit
const UPSTREAM_TIMEOUT_MS = 55000;

export const config = {
  api: {
    bodyParser: false
  }
};

function sendResponse(res, statusCode, contentType, payload) {
  if (typeof res.status === "function" && typeof res.setHeader === "function") {
    res.status(statusCode);
    res.setHeader("Content-Type", contentType);
    if (typeof res.send === "function") {
      return res.send(payload);
    }
  }
  res.statusCode = statusCode;
  if (typeof res.setHeader === "function") {
    res.setHeader("Content-Type", contentType);
  }
  return res.end(payload);
}

function sendJson(res, statusCode, obj) {
  return sendResponse(res, statusCode, "application/json", JSON.stringify(obj));
}

async function readRawBody(req, maxBytes) {
  if (Buffer.isBuffer(req.body)) {
    if (req.body.length > maxBytes) {
      throw Object.assign(new Error("Upload exceeds maximum allowed size"), {
        statusCode: 413
      });
    }
    return req.body;
  }
  if (typeof req.body === "string") {
    const buf = Buffer.from(req.body, "utf8");
    if (buf.length > maxBytes) {
      throw Object.assign(new Error("Upload exceeds maximum allowed size"), {
        statusCode: 413
      });
    }
    return buf;
  }

  const chunks = [];
  let total = 0;
  for await (const chunk of req) {
    const buf = Buffer.isBuffer(chunk) ? chunk : Buffer.from(chunk);
    total += buf.length;
    if (total > maxBytes) {
      throw Object.assign(new Error("Upload exceeds maximum allowed size"), {
        statusCode: 413
      });
    }
    chunks.push(buf);
  }
  return Buffer.concat(chunks);
}

export default async function handler(req, res) {
  // Only accept submission and polling requests.
  if (req.method !== "POST" && req.method !== "GET") {
    if (typeof res.setHeader === "function") {
      res.setHeader("Allow", "GET, POST");
    }
    return sendJson(res, 405, { error: "Method not allowed" });
  }

  try {
    const upstreamUrl = new URL(PLSDB_API);

    // Forward polling parameters, e.g. ?job_id=...
    if (req.method === "GET") {
      upstreamUrl.search = new URL(req.url, "http://localhost").search;
    }

    const headers = {
      Accept: "application/json"
    };

    const options = {
      method: req.method,
      headers,
      redirect: "follow",
      signal: AbortSignal.timeout(UPSTREAM_TIMEOUT_MS)
    };

    // Preserve the multipart boundary and buffer the body so redirects and retries work reliably.
    if (req.method === "POST") {
      const contentType = req.headers["content-type"];

      if (!contentType || !contentType.includes("multipart/form-data")) {
        return sendJson(res, 400, {
          error: "Expected multipart/form-data containing a FASTA file"
        });
      }

      const rawBody = await readRawBody(req, MAX_UPLOAD_BYTES);
      headers["Content-Type"] = contentType;
      headers["Content-Length"] = String(rawBody.length);
      options.body = rawBody;
    }

    const upstream = await fetch(upstreamUrl, options);
    const responseBody = Buffer.from(await upstream.arrayBuffer());
    const respType = upstream.headers.get("content-type") || "application/json";

    return sendResponse(res, upstream.status, respType, responseBody);
  } catch (error) {
    if (error && error.statusCode === 413) {
      return sendJson(res, 413, { error: error.message });
    }
    const isTimeout = error && (error.name === "TimeoutError" || error.name === "AbortError");
    console.error("PLSDB proxy error:", error);

    return sendJson(res, isTimeout ? 504 : 502, {
      error: isTimeout
        ? "PLSDB API request timed out"
        : "Could not communicate with the PLSDB API",
      details: error.message
    });
  }
}

