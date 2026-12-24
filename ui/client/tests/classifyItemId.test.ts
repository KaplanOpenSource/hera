// @vitest-environment node
import { describe, it, expect } from 'vitest';
import {
  CENTRAL_REPO_FOLDER_ID,
  classifyItemId,
  idDocId,
  idRepoId,
  ItemKind,
  PROJECT_FILES_ID,
} from '../src/shared/idDocId';
import { makeChatId } from '../src/components/chat/makeChatId';

describe('classifyItemId', () => {
  it('classifies the central repo folder id', () => {
    expect(classifyItemId(CENTRAL_REPO_FOLDER_ID)).toBe(ItemKind.CentralRepo);
  });

  it('classifies split ids', () => {
    expect(classifyItemId('split_/toolkit=MyToolkit')).toBe(ItemKind.Split);
    expect(classifyItemId('split_field=value')).toBe(ItemKind.Split);
  });

  it('classifies document ids', () => {
    expect(classifyItemId(idDocId('abc123'))).toBe(ItemKind.Document);
  });

  it('classifies the project files id', () => {
    expect(classifyItemId(PROJECT_FILES_ID)).toBe(ItemKind.Files);
  });

  it('classifies repo ids', () => {
    expect(classifyItemId(idRepoId('my_repo'))).toBe(ItemKind.Repo);
  });

  it('classifies chat ids before any other kind', () => {
    expect(classifyItemId(makeChatId())).toBe(ItemKind.Chat);
    expect(classifyItemId(idDocId('chat-x'))).toBe(ItemKind.Document);
  });

  it('falls back to config for unrecognized ids', () => {
    expect(classifyItemId('config')).toBe(ItemKind.Config);
    expect(classifyItemId('anything-else')).toBe(ItemKind.Config);
  });

  it('checks split before document and repo (prefixes are distinct)', () => {
    // A split id never looks like a document or repo id, and vice versa.
    expect(classifyItemId('split_/toolkit=X')).toBe(ItemKind.Split);
    expect(classifyItemId(idDocId('split_looking'))).toBe(ItemKind.Document);
  });
});
