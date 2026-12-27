import { describe, it, expect, vi, beforeEach, afterEach } from 'vitest';
import { act, cleanup, render } from '@testing-library/react';
import { mockApiCall } from './helpers/mockApiCall';

vi.mock('../src/shared/baseurl', () => ({ BASEURL: 'http://test' }));
vi.mock('../src/io/snackbar', () => ({ pushInfo: vi.fn() }));

const { useShownDoc } = await import('../src/components/details/useShownDoc');
const { ProjectObj } = await import('../src/objects/ProjectObj');
const { useProjectStore } = await import('../src/stores/useProjectStore');

afterEach(() => { cleanup(); });

let mockPostJson: ReturnType<typeof vi.fn>;

const configDoc = (filesDirectory: string) => ({
  _id: { $oid: 'cfg1' },
  _cls: 'Cache',
  projectName: 'P',
  desc: { datasourceName: 'config', filesDirectory },
  type: 'P__config__',
  resource: '',
  dataFormat: 'string',
});

const project = (filesDirectory: string) => ({ name: 'P', documents: [configDoc(filesDirectory)] });

beforeEach(() => {
  vi.clearAllMocks();
  mockPostJson = mockApiCall().postJson;
  useProjectStore.setState({
    currProjectName: 'P',
    currProject: project('/old') as any,
    editedDocs: {},
  });
});

// Drives the hook from a throwaway component, on the config document.
const mountHook = () => {
  const held: { save?: () => Promise<void>, edit?: (desc: object) => void } = {};
  const Probe = () => {
    const docObj = new ProjectObj(project('/old') as any).allDocuments[0];
    const { setShownDoc, saveShownDoc } = useShownDoc(docObj);
    held.save = saveShownDoc;
    held.edit = (desc: object) => {
      return setShownDoc({ ...docObj.data, desc: { ...docObj.data.desc, ...desc } } as any);
    };
    return null;
  };
  render(<Probe />);
  return held;
};

const paths = () => {
  return mockPostJson.mock.calls.map(c => c[0]);
};

describe('saving the config document', () => {
  it('detects notebooks in the new folder when the folder changed', async () => {
    const held = mountHook();
    await act(async () => { held.edit!({ filesDirectory: '/new' }); });

    mockPostJson.mockResolvedValueOnce({ document: configDoc('/new'), project: project('/new') });
    mockPostJson.mockResolvedValueOnce({ project: project('/new'), addedNotebooks: 0 });
    await act(async () => { await held.save!(); });

    expect(paths()).toEqual(['/document/update', '/project/detectNotebooks']);
    expect(mockPostJson.mock.calls[1][1]).toEqual({ projectName: 'P', filesDirectory: '/new' });
  });

  it('does not detect notebooks when the folder stayed the same', async () => {
    const held = mountHook();
    await act(async () => { held.edit!({ note: 'x' }); });

    mockPostJson.mockResolvedValueOnce({ document: configDoc('/old'), project: project('/old') });
    await act(async () => { await held.save!(); });

    expect(paths()).toEqual(['/document/update']);
  });

  it('does not detect notebooks when the save failed', async () => {
    const held = mountHook();
    await act(async () => { held.edit!({ filesDirectory: '/new' }); });

    mockPostJson.mockResolvedValueOnce(null);
    await act(async () => { await held.save!(); });

    expect(paths()).toEqual(['/document/update']);
  });
});
