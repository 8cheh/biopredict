import test from 'node:test'
import assert from 'node:assert/strict'
import { mkdtempSync, mkdirSync, writeFileSync, rmSync } from 'node:fs'
import { tmpdir } from 'node:os'
import { join } from 'node:path'

import * as plugin from '../index.js'

test('venvPythonPath resolves platform-specific venv python', () => {
  assert.equal(typeof plugin.venvPythonPath, 'function', 'venvPythonPath should be exported')
  assert.equal(
    plugin.venvPythonPath('/repo', 'win32').replace(/\\/g, '/'),
    '/repo/.venv/Scripts/python.exe',
  )
  assert.equal(
    plugin.venvPythonPath('/repo', 'linux').replace(/\\/g, '/'),
    '/repo/.venv/bin/python',
  )
  assert.equal(
    plugin.venvPythonPath('/repo', 'darwin').replace(/\\/g, '/'),
    '/repo/.venv/bin/python',
  )
})

test('preflight succeeds on Linux/macOS when .venv/bin/python exists', () => {
  assert.equal(typeof plugin.preflight, 'function', 'preflight should be exported')
  const tmp = mkdtempSync(join(tmpdir(), 'biopredict-venv-'))
  try {
    mkdirSync(join(tmp, '.venv', 'bin'), { recursive: true })
    writeFileSync(join(tmp, '.venv', 'bin', 'python'), '#!/bin/sh\n')
    const problems = plugin.preflight({ root: tmp, platform: 'linux', checkImport: () => false })
    assert.deepEqual(problems, [])
  } finally {
    rmSync(tmp, { recursive: true, force: true })
  }
})

test('preflight succeeds without .venv when system python has required dependencies', () => {
  const tmp = mkdtempSync(join(tmpdir(), 'biopredict-sys-'))
  try {
    const problems = plugin.preflight({
      root: tmp,
      platform: 'linux',
      checkImport: cmd => cmd === 'python3',
    })
    assert.deepEqual(problems, [])
    const resolved = plugin.resolvePython({
      root: tmp,
      platform: 'linux',
      checkImport: cmd => cmd === 'python3',
    })
    assert.equal(resolved?.python, 'python3')
    assert.equal(resolved?.source, 'system')
  } finally {
    rmSync(tmp, { recursive: true, force: true })
  }
})

test('preflight reports platform-matching venv path when no usable python exists', () => {
  const tmp = mkdtempSync(join(tmpdir(), 'biopredict-none-'))
  try {
    const problems = plugin.preflight({ root: tmp, platform: 'linux', checkImport: () => false })
    assert.equal(problems.length, 1)
    assert.match(problems[0], /\.venv\/bin\/python/)
  } finally {
    rmSync(tmp, { recursive: true, force: true })
  }
})
